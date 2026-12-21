"""Pure-Python offline VCF / VCF.gz parser (zero native C dependencies, Windows-safe).

Supports:
- Standard VCF 4.x (.vcf and .vcf.gz / BGZF)
- Single-sample, multi-sample, and site-only VCFs
- Multi-allelic ALT splitting and per-sample genotype (GT) filtering
- Ensembl VEP (CSQ), SnpEff (ANN), ANNOVAR (Gene.refGene / AAChange.refGene), rsID, and raw coordinates
- Automatic GRCh38 vs GRCh37 genome build detection from header metadata/contigs
"""

from __future__ import annotations

import gzip
import re
from pathlib import Path
from typing import Any

import pyarrow as pa

from vcf_join.extraction.normalizer import (
    normalize_cdna_change,
    normalize_protein_change,
    protein_to_codon,
    protein_to_codon_number,
)
from vcf_join.references.hgnc import HgncLookup

VCF_VARIANTS_SCHEMA = pa.schema(
    [
        ("vcf_file", pa.string()),
        ("sample_id", pa.string()),
        ("genome_build", pa.string()),
        ("chrom", pa.string()),
        ("pos", pa.int64()),
        ("ref", pa.string()),
        ("alt", pa.string()),
        ("filter_status", pa.string()),
        ("genotype", pa.string()),
        ("rsid", pa.string()),
        ("gene", pa.string()),
        ("hgvs_p", pa.string()),
        ("codon", pa.string()),
        ("codon_num", pa.string()),
        ("hgvs_c", pa.string()),
        ("exon", pa.string()),
        ("consequence", pa.string()),
        ("impact", pa.string()),
        ("clnsig", pa.string()),
    ]
)

_RSID_RE = re.compile(r"\b(rs\d+)\b", re.IGNORECASE)
_CSQ_FORMAT_RE = re.compile(r"Format:\s*([^\"'>]+)", re.IGNORECASE)
_ANN_FORMAT_RE = re.compile(r"Functional annotations:\s*'([^']+)'", re.IGNORECASE)
_ANN_FORMAT_FALLBACK_RE = re.compile(r"Functional annotations:\s*([^\"'>]+)", re.IGNORECASE)
_CONTIG_LEN_RE = re.compile(r"ID=(?:chr)?1\b.*length=(\d+)", re.IGNORECASE)
_BUILD38_RE = re.compile(r"(?:GRCh38|hg38|NC_000001\.11)", re.IGNORECASE)
_BUILD37_RE = re.compile(r"(?:GRCh37|hg19|b37|NC_000001\.10)", re.IGNORECASE)


def _normalize_chrom(raw: str) -> str:
    c = raw.strip()
    if c.lower().startswith("chr"):
        c = c[3:]
    return c.upper()


def _parse_info_dict(info_field: str) -> dict[str, str]:
    out: dict[str, str] = {}
    if not info_field or info_field == ".":
        return out
    for part in info_field.split(";"):
        if "=" in part:
            k, v = part.split("=", 1)
            out[k] = v
        elif part:
            out[part] = "1"
    return out


def _extract_exon_key(rank_str: str) -> str:
    """Convert VEP/SnpEff rank like '19/28' or 'exon19' -> 'EXON19'."""
    s = rank_str.strip()
    if not s:
        return ""
    m = re.match(r"^(?:exon\s*)?(\d{1,3})(?:/\d+)?$", s, re.IGNORECASE)
    if m:
        return f"EXON{m.group(1)}"
    return ""


def _parse_annovar_aachange(raw: str) -> tuple[str, str, str]:
    """Parse ANNOVAR AAChange.refGene (e.g. 'BRAF:NM_004333:exon15:c.T1799A:p.V600E')."""
    if not raw or raw == ".":
        return "", "", ""
    # Take first informative entry
    for entry in raw.split(","):
        parts = entry.split(":")
        exon = ""
        hgvs_c = ""
        hgvs_p = ""
        for p in parts:
            pl = p.lower()
            if pl.startswith("exon"):
                exon = _extract_exon_key(p)
            elif pl.startswith("c."):
                # ANNOVAR uses c.T1799A or c.1799T>A
                norm_c = normalize_cdna_change(p)
                if norm_c:
                    hgvs_c = norm_c
                else:
                    m_alt = re.match(r"^c\.([ACGT])(\d+)([ACGT])$", p, re.IGNORECASE)
                    if m_alt:
                        hgvs_c = f"c.{m_alt.group(2)}{m_alt.group(1).upper()}>{m_alt.group(3).upper()}"
            elif pl.startswith("p."):
                norm_p = normalize_protein_change(p)
                if norm_p:
                    hgvs_p = norm_p
        if hgvs_p or hgvs_c or exon:
            return hgvs_p, hgvs_c, exon
    return "", "", ""


def _pick_best_annotation(
    entries: list[dict[str, str]],
    target_alt: str,
) -> dict[str, str]:
    """Select the highest-priority VEP CSQ / SnpEff ANN annotation for a given ALT allele."""
    if not entries:
        return {}
    impact_rank = {"HIGH": 4, "MODERATE": 3, "LOW": 2, "MODIFIER": 1, "": 0}

    matching = [e for e in entries if not e.get("allele") or e.get("allele").upper() == target_alt.upper()]
    pool = matching if matching else entries

    def _score(e: dict[str, str]) -> tuple[int, int, int, int]:
        return (
            1 if e.get("pick") == "1" else 0,
            1 if e.get("hgvs_p") else 0,
            impact_rank.get((e.get("impact") or "").upper(), 0),
            1 if e.get("gene") else 0,
        )

    return max(pool, key=_score)


def _extract_csq_or_ann(
    raw_value: str,
    col_names: list[str],
    target_alt: str,
) -> dict[str, str]:
    """Parse VEP CSQ or SnpEff ANN pipe-delimited entries using header-discovered column names."""
    if not raw_value or not col_names:
        return {}
    idx = {name.strip().upper(): i for i, name in enumerate(col_names)}

    def _get(fields: list[str], *candidates: str) -> str:
        for c in candidates:
            pos = idx.get(c)
            if pos is not None and pos < len(fields):
                val = fields[pos].strip()
                if val:
                    return val
        return ""

    parsed: list[dict[str, str]] = []
    for entry in raw_value.split(","):
        fields = entry.split("|")
        gene = _get(fields, "SYMBOL", "GENE_NAME", "GENE")
        hgvs_p_raw = _get(fields, "HGVSP", "HGVS.P")
        hgvs_c_raw = _get(fields, "HGVSC", "HGVS.C")
        exon_raw = _get(fields, "EXON", "RANK")
        rs_raw = _get(fields, "EXISTING_VARIATION")
        rs_match = _RSID_RE.search(rs_raw) if rs_raw else None
        parsed.append(
            {
                "allele": _get(fields, "ALLELE"),
                "gene": gene,
                "hgvs_p": normalize_protein_change(hgvs_p_raw) or "",
                "hgvs_c": normalize_cdna_change(hgvs_c_raw) or "",
                "exon": _extract_exon_key(exon_raw),
                "consequence": _get(fields, "CONSEQUENCE", "ANNOTATION"),
                "impact": _get(fields, "IMPACT", "ANNOTATION_IMPACT"),
                "clnsig": _get(fields, "CLIN_SIG", "CLINVAR"),
                "rsid": rs_match.group(1).lower() if rs_match else "",
                "pick": _get(fields, "PICK"),
            }
        )
    return _pick_best_annotation(parsed, target_alt)


def _sample_has_alt(gt: str, alt_index: int) -> bool:
    """Return True if a VCF GT string (e.g. '0/1', '1|2') contains alt_index (1-based)."""
    if not gt or gt in (".", "./.", ".|."):
        return False
    alleles = re.split(r"[/|]", gt)
    target = str(alt_index)
    return target in alleles


def parse_vcf_file(
    vcf_path: Path,
    *,
    hgnc: HgncLookup | None = None,
    pass_only: bool = True,
    genome_build_override: str | None = None,
) -> list[dict[str, Any]]:
    """Parse a single .vcf or .vcf.gz file completely offline into normalized variant dicts."""
    vcf_path = Path(vcf_path)
    opener = gzip.open if vcf_path.name.lower().endswith(".gz") else open

    csq_cols: list[str] = []
    ann_cols: list[str] = []
    detected_build = "GRCh38"
    build_detected_explicitly = False
    sample_names: list[str] = []
    rows: list[dict[str, Any]] = []

    with opener(vcf_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line:
                continue
            if line.startswith("##"):
                if not build_detected_explicitly:
                    if _BUILD38_RE.search(line):
                        detected_build = "GRCh38"
                        build_detected_explicitly = True
                    elif _BUILD37_RE.search(line):
                        detected_build = "GRCh37"
                        build_detected_explicitly = True
                    elif line.startswith("##contig="):
                        m_len = _CONTIG_LEN_RE.search(line)
                        if m_len:
                            c1_len = int(m_len.group(1))
                            if c1_len == 248956422:
                                detected_build = "GRCh38"
                                build_detected_explicitly = True
                            elif c1_len == 249250621:
                                detected_build = "GRCh37"
                                build_detected_explicitly = True

                if "ID=CSQ," in line:
                    m = _CSQ_FORMAT_RE.search(line)
                    if m:
                        csq_cols = [c.strip() for c in m.group(1).split("|")]
                elif "ID=ANN," in line:
                    m = _ANN_FORMAT_RE.search(line) or _ANN_FORMAT_FALLBACK_RE.search(line)
                    if m:
                        ann_cols = [c.strip() for c in m.group(1).split("|")]
                continue

            if line.startswith("#CHROM"):
                hdr = line.rstrip("\r\n").split("\t")
                if len(hdr) > 9:
                    sample_names = [s.strip() for s in hdr[9:]]
                continue

            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 8:
                continue

            flt = parts[6].strip()
            if pass_only and flt not in ("PASS", "."):
                continue

            chrom = _normalize_chrom(parts[0])
            try:
                pos = int(parts[1])
            except ValueError:
                continue
            id_col = parts[2].strip()
            ref = parts[3].strip().upper()
            alts = [a.strip().upper() for a in parts[4].split(",") if a.strip() and a.strip() != "."]
            if not alts:
                continue

            info = _parse_info_dict(parts[7])
            id_rs = _RSID_RE.search(id_col)
            base_rsid = id_rs.group(1).lower() if id_rs else ""
            if not base_rsid and "RS" in info:
                rs_raw = info["RS"].strip()
                base_rsid = f"rs{rs_raw}" if rs_raw.isdigit() else rs_raw.lower()
            if not base_rsid:
                for av_key in ("avsnp150", "avsnp147", "dbSNP"):
                    if av_key in info and info[av_key].lower().startswith("rs"):
                        base_rsid = info[av_key].lower()
                        break

            # Determine GT index if FORMAT/samples present
            gt_idx: int | None = None
            sample_fields: list[str] = []
            if len(parts) >= 10 and sample_names:
                fmt_parts = parts[8].split(":")
                if "GT" in fmt_parts:
                    gt_idx = fmt_parts.index("GT")
                sample_fields = parts[9:]

            effective_build = (
                genome_build_override.upper()
                if genome_build_override and genome_build_override.lower() != "auto"
                else detected_build
            )
            if effective_build == "GRCH38":
                effective_build = "GRCh38"
            elif effective_build == "GRCH37":
                effective_build = "GRCh37"

            for alt_i, alt in enumerate(alts, start=1):
                # Resolve sample carriers
                carriers: list[tuple[str, str]] = []
                if sample_names and sample_fields and gt_idx is not None:
                    for s_name, s_val in zip(sample_names, sample_fields):
                        s_tokens = s_val.split(":")
                        gt = s_tokens[gt_idx] if gt_idx < len(s_tokens) else ""
                        if _sample_has_alt(gt, alt_i):
                            carriers.append((s_name, gt))
                    if not carriers:
                        continue
                else:
                    # Site-only VCF or no GT field
                    carriers.append((vcf_path.name.split(".")[0], "."))

                # Extract functional annotations (CSQ -> ANN -> ANNOVAR -> generic INFO)
                ann_data: dict[str, str] = {}
                if "CSQ" in info and csq_cols:
                    ann_data = _extract_csq_or_ann(info["CSQ"], csq_cols, alt)
                elif "ANN" in info and ann_cols:
                    ann_data = _extract_csq_or_ann(info["ANN"], ann_cols, alt)

                gene = ann_data.get("gene", "")
                hgvs_p = ann_data.get("hgvs_p", "")
                hgvs_c = ann_data.get("hgvs_c", "")
                exon = ann_data.get("exon", "")
                consequence = ann_data.get("consequence", "")
                impact = ann_data.get("impact", "")
                clnsig = ann_data.get("clnsig", "")
                rsid = base_rsid or ann_data.get("rsid", "")

                # ANNOVAR fallback
                if not gene and "Gene.refGene" in info and info["Gene.refGene"] != ".":
                    gene = info["Gene.refGene"].split("\\x3b", 1)[0].split(";", 1)[0].split(",", 1)[0]
                if (not hgvs_p or not hgvs_c) and "AAChange.refGene" in info:
                    ap, ac, aex = _parse_annovar_aachange(info["AAChange.refGene"])
                    hgvs_p = hgvs_p or ap
                    hgvs_c = hgvs_c or ac
                    exon = exon or aex
                if not consequence and "ExonicFunc.refGene" in info and info["ExonicFunc.refGene"] != ".":
                    consequence = info["ExonicFunc.refGene"]

                # Generic INFO fallbacks
                if not gene:
                    if "GENE" in info:
                        gene = info["GENE"].split(",", 1)[0]
                    elif "GENEINFO" in info:
                        gene = info["GENEINFO"].split("|", 1)[0].split(":", 1)[0]
                if not hgvs_p and "HGVSP" in info:
                    hgvs_p = normalize_protein_change(info["HGVSP"]) or ""
                if not hgvs_c and "HGVSC" in info:
                    hgvs_c = normalize_cdna_change(info["HGVSC"]) or ""
                if not exon and "EXON" in info:
                    exon = _extract_exon_key(info["EXON"])
                if not clnsig:
                    for ck in ("CLNSIG", "CLINVAR"):
                        if ck in info and info[ck] != ".":
                            clnsig = info[ck]
                            break

                # Normalize gene via HGNC if available
                gene_up = gene.strip().upper()
                if gene_up and hgnc is not None:
                    gene_up = hgnc.resolve(gene_up) or gene_up

                codon = protein_to_codon(hgvs_p) if hgvs_p else ""
                codon_num = protein_to_codon_number(hgvs_p) if hgvs_p else ""

                for s_id, gt in carriers:
                    rows.append(
                        {
                            "vcf_file": vcf_path.name,
                            "sample_id": s_id,
                            "genome_build": effective_build,
                            "chrom": chrom,
                            "pos": pos,
                            "ref": ref,
                            "alt": alt,
                            "filter_status": flt,
                            "genotype": gt,
                            "rsid": rsid,
                            "gene": gene_up,
                            "hgvs_p": hgvs_p,
                            "codon": codon or "",
                            "codon_num": codon_num or "",
                            "hgvs_c": hgvs_c,
                            "exon": exon,
                            "consequence": consequence,
                            "impact": impact,
                            "clnsig": clnsig,
                        }
                    )

    return rows
