"""Deterministic rule-based mutation & biomarker criteria extractor for clinical trials.

Zero LLMs. Fully auditable: every extracted row includes match_level, polarity,
source_field, matched_snippet, and parser_version.
"""

from __future__ import annotations

import json
import os
import re
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import pyarrow as pa
import pyarrow.parquet as pq

from vcf_join import PARSER_VERSION
from vcf_join.config import DataPaths
from vcf_join.extraction.normalizer import (
    expand_slash_genes,
    normalize_cdna_change,
    normalize_protein_change,
    protein_to_codon,
)
from vcf_join.extraction.stopwords import CONTEXT_SENSITIVE_GENES, EFFECTIVE_HARD_STOPWORDS
from vcf_join.references.hgnc import HgncLookup, load_hgnc_lookup

TRIAL_CRITERIA_SCHEMA = pa.schema(
    [
        ("registry", pa.string()),
        ("trial_id", pa.string()),
        ("match_level", pa.string()),  # exact_variant | codon_exon | rsid | gene_level
        ("gene", pa.string()),
        ("variant_key", pa.string()),  # e.g. BRAF:V600E, BRAF:V600, EGFR:EXON19, rs113488022, BRCA1
        ("variant_display", pa.string()),
        ("polarity", pa.string()),  # inclusion | exclusion | mentioned
        ("source_field", pa.string()),  # eligibility_inclusion | eligibility_exclusion | brief_title | keywords | brief_summary
        ("matched_snippet", pa.string()),
        ("parser_version", pa.string()),
    ]
)

# --- Section splitting (Inclusion vs Exclusion) ---
_INCLUSION_HDR_RE = re.compile(
    r"(?:^|\n)\s*(?:key\s+)?inclusion\s+criteria\s*:?", re.IGNORECASE
)
_EXCLUSION_HDR_RE = re.compile(
    r"(?:^|\n)\s*(?:key\s+)?exclusion\s+criteria\s*:?", re.IGNORECASE
)

# --- Negation / wild-type cues (scoped tightly around the mention) ---
_NEGATION_BEFORE_RE = re.compile(
    r"\b(?:no\s+(?:known\s+|evidence\s+of\s+|documented\s+)?|without|absence\s+of|absent|"
    r"negative\s+for|lacking|lack\s+of|free\s+of|excluding|excluded|ruled\s+out|"
    r"non[- ]?mutated|unmutated|not\s+harboring|do\s+not\s+have|must\s+not\s+have)\b",
    re.IGNORECASE,
)
_EXCLUSION_DOUBLE_NEG_RE = re.compile(
    r"\b(?:without|absence\s+of|negative\s+for|lacking|lack\s+of|non[- ]?mutated|unmutated)\b",
    re.IGNORECASE,
)
_NEGATION_AFTER_RE = re.compile(
    r"^\s*(?:is\s+|are\s+|status\s+)?(?:wild[- ]?type|wildtype|wt\b|negative\b|absent\b|excluded\b|not\s+present\b|not\s+detected\b|unmutated\b)",
    re.IGNORECASE,
)

# --- False-positive local contexts (e.g., eGFR renal function, MET criteria) ---
_RENAL_EGFR_CASE_RE = re.compile(r"\beGFR\b")
_RENAL_CONTEXT_RE = re.compile(
    r"\b(?:estimated\s+glomerular|ml/min|creatinine|renal\s+function|kidney\s+function|cockcroft|mdrd|ckd-epi)\b",
    re.IGNORECASE,
)
_FALSE_MET_RE = re.compile(
    r"\bMET\s+(?:the\s+|all\s+|any\s+|inclusion|exclusion|eligibility|criteria|endpoint|requirements?|definition)\b",
    re.IGNORECASE,
)

# --- Genomic alteration keywords (trigger words for gene-level matching) ---
_ALTERATION_WORDS = (
    r"mutations?|mutated|mutants?|alterations?|variants?|aberrations?|pathogenic|"
    r"amplifications?|amplified|fusions?|rearrangements?|rearranged|translocations?|"
    r"deletions?|insertions?|indels?|duplications?|skipping|activating|inactivating|"
    r"loss[- ]of[- ]function|gain[- ]of[- ]function|deficien(?:cy|t)|"
    r"germline|somatic|oncogenic|driver|biomarkers?|positive|overexpress(?:ion|ed)"
)

# Pattern 1: dbSNP rsID (e.g., rs113488022)
_RSID_RE = re.compile(r"\b(rs\d{4,12})\b", re.IGNORECASE)

# Pattern 2: Gene + protein change(s), e.g.:
#   BRAF V600E, BRAF V600E/K, BRAF p.Val600Glu, KRAS G12C/D/V, EGFR T790M, ABL1 T315I
#   Also catches V600 (codon-only) when followed by mutation/mutated/mutant/positive/status
_GENE_TOKEN = r"(?:[A-Z][A-Z0-9-]{1,10}(?:/[A-Z0-9-]{1,10}){0,3}|[Cc]-[A-Z]{3,6}|[KkNnHh]-[Rr][Aa][Ss])"

_GENE_PROTEIN_RE = re.compile(
    rf"\b(?P<gene>{_GENE_TOKEN})\b"
    r"(?:\s+(?:gene|mutation|mutated|variant|allele|codon))?"
    r"[\s:(\[]+"
    r"(?P<mut>(?:p\.)?(?:[A-Z][a-z]{2}\d{1,5}(?:[A-Z][a-z]{2}|\*|fs|del|ins|dup)|"
    r"[ACDEFGHIKLMNPQRSTVWY]\d{1,5}(?:[ACDEFGHIKLMNPQRSTVWY\*](?:/[ACDEFGHIKLMNPQRSTVWY\*])*|fs|del|ins|dup)))"
    r"(?=$|[\s,;.)\]/])"
)

# Pattern 2b: Gene + codon-only (e.g., "BRAF V600 mutation", "IDH1 R132 mutant", "KRAS codon 12")
_GENE_CODON_AA_RE = re.compile(
    rf"\b(?P<gene>{_GENE_TOKEN})\b"
    r"(?:\s+(?:gene|codon))?[\s:(]+"
    r"(?P<codon>(?:p\.)?[ACDEFGHIKLMNPQRSTVWY]\d{2,4})"
    r"(?:\s+(?:mutations?|mutated|mutants?|variants?|positive|alterations?|status)|\b(?=\s*/\s*[A-Z]\d{2,4}))"
)

_GENE_CODON_NUM_RE = re.compile(
    rf"\b(?P<gene>{_GENE_TOKEN})\b"
    r"\s+codon\s*(?P<num>\d{1,4})(?:\s*(?:/|or|and|,)\s*(?:codon\s*)?(?P<num2>\d{1,4}))?",
    re.IGNORECASE,
)

# Pattern 3: Gene + cDNA HGVS (e.g., "BRAF c.1799T>A", "CFTR c.1521_1523del")
_GENE_CDNA_RE = re.compile(
    rf"\b(?P<gene>{_GENE_TOKEN})\b"
    r"[\s:(]+"
    r"(?P<cdna>c\.\d+(?:[+-]\d+)?(?:_\d+(?:[+-]\d+)?)?(?:[ACGT]>[ACGT]|del[ACGT]*|ins[ACGT]*|dup[ACGT]*))",
    re.IGNORECASE,
)

# Pattern 4: Gene + exon alteration (e.g., "EGFR exon 19 deletion", "MET exon 14 skipping", "EGFR ex19del", "ERBB2 ex20ins")
_GENE_EXON_RE = re.compile(
    rf"\b(?P<gene>{_GENE_TOKEN})\b"
    r"[\s:(\-]*"
    r"(?:exon\s*(?P<exnum>\d{1,3})|ex(?P<exshort>\d{1,3}))"
    r"(?:\s*(?P<exkind>del(?:etion)?|ins(?:ertion)?|skipping|mut(?:ation|ated|ant)?|alteration))?",
    re.IGNORECASE,
)

# Pattern 5: Gene-level alteration mention:
#   "BRCA1/2 mutation", "ALK rearrangement", "HER2 amplification", "KRAS wild-type",
#   "mutated TP53", "pathogenic PALB2 variant"
_GENE_AFTER_ALT_RE = re.compile(
    rf"\b(?P<gene>{_GENE_TOKEN})\b"
    r"(?:\s+(?:gene|status|or\s+[A-Z][A-Z0-9-]{1,8}))?"
    rf"\s+(?P<kw>{_ALTERATION_WORDS}|wild[- ]?type|wildtype)\b",
    re.IGNORECASE,
)

_ALT_BEFORE_GENE_RE = re.compile(
    rf"\b(?P<kw>mutated|mutant|pathogenic|germline|somatic|activating|oncogenic|amplified|rearranged|deficient)\s+"
    rf"(?P<gene>{_GENE_TOKEN})\b",
    re.IGNORECASE,
)

# Clauses that explicitly mention genomic/biomarker context at all (fast pre-filter)
_CLAUSE_HAS_BIOMARKER_RE = re.compile(
    rf"\b(?:{_ALTERATION_WORDS}|wild[- ]?type|wildtype|exon|codon|rs\d{{4,}}|c\.\d+|p\.[A-Z]|[A-Z]\d{{2,4}}[A-Z])\b",
    re.IGNORECASE,
)


def split_eligibility_sections(text: str) -> list[tuple[str, str]]:
    """Split ClinicalTrials.gov eligibilityCriteria into (section_name, body) pairs."""
    if not text or not text.strip():
        return []

    markers: list[tuple[int, int, str]] = []
    for m in _INCLUSION_HDR_RE.finditer(text):
        markers.append((m.start(), m.end(), "eligibility_inclusion"))
    for m in _EXCLUSION_HDR_RE.finditer(text):
        markers.append((m.start(), m.end(), "eligibility_exclusion"))

    if not markers:
        return [("eligibility_inclusion", text)]

    markers.sort(key=lambda x: x[0])
    sections: list[tuple[str, str]] = []

    if markers[0][0] > 0:
        preamble = text[: markers[0][0]].strip()
        if preamble:
            sections.append(("eligibility_inclusion", preamble))

    for idx, (_, end, sec_name) in enumerate(markers):
        next_start = markers[idx + 1][0] if idx + 1 < len(markers) else len(text)
        body = text[end:next_start].strip()
        if body:
            sections.append((sec_name, body))
    return sections


def _split_clauses(text: str) -> list[str]:
    """Split section body into bullet/sentence clauses so negation stays local."""
    clauses: list[str] = []
    for line in re.split(r"[\r\n]+", text):
        line = line.strip()
        if not line:
            continue
        # Further split on '; ' or '. ' when followed by uppercase/digit
        for part in re.split(r";\s+|\.\s+(?=[A-Z0-9])", line):
            part = part.strip()
            if part:
                clauses.append(part)
    return clauses


def _determine_polarity(section: str, clause: str, match_start: int, match_end: int) -> str:
    """Compute inclusion / exclusion / mentioned taking section and local negation into account."""
    before = clause[max(0, match_start - 55) : match_start]
    span_and_after = clause[match_start : min(len(clause), match_end + 35)]
    after = clause[match_end : min(len(clause), match_end + 35)]

    wildtype_or_after = bool(_NEGATION_AFTER_RE.search(after)) or bool(
        re.search(r"\b(?:wild[- ]?type|wildtype|unmutated|non[- ]?mutated)\b", span_and_after, re.IGNORECASE)
    )

    if section == "eligibility_inclusion":
        negated = bool(_NEGATION_BEFORE_RE.search(before)) or wildtype_or_after
        return "exclusion" if negated else "inclusion"
    if section == "eligibility_exclusion":
        # Only flip to inclusion on explicit absence/wild-type phrasing (avoid flipping on "testing is not required")
        double_neg = bool(_EXCLUSION_DOUBLE_NEG_RE.search(before)) or wildtype_or_after
        return "inclusion" if double_neg else "exclusion"
    # Title / keywords / summary
    negated = bool(_NEGATION_BEFORE_RE.search(before)) or wildtype_or_after
    return "exclusion" if negated else "mentioned"


def _make_snippet(clause: str, start: int, end: int, max_len: int = 180) -> str:
    """Return a clean verbatim snippet centered around the matched span."""
    clean = " ".join(clause.split())
    if len(clean) <= max_len:
        return clean
    half = max_len // 2
    mid = (start + end) // 2
    lo = max(0, mid - half)
    hi = min(len(clause), lo + max_len)
    lo = max(0, hi - max_len)
    snippet = " ".join(clause[lo:hi].split())
    if lo > 0:
        snippet = "..." + snippet
    if hi < len(clause):
        snippet = snippet + "..."
    return snippet


def _resolve_genes(
    raw_token: str,
    clause: str,
    match_start: int,
    match_end: int,
    hgnc: HgncLookup,
    *,
    is_specific_variant: bool,
) -> list[str]:
    """Validate and canonicalize a raw gene token (with slash expansion + stopword + context checks)."""
    # Reject lowercase tokens (prevents 'met criteria', 'all patients', 'eGFR' renal function)
    if raw_token == raw_token.lower():
        return []
    if raw_token == "eGFR":
        return []

    resolved: list[str] = []
    for part in expand_slash_genes(raw_token):
        up = part.strip().upper()
        if not up or len(up) < 2:
            continue
        if up in EFFECTIVE_HARD_STOPWORDS:
            continue

        # Special false-positive guards
        if up == "EGFR" and (_RENAL_EGFR_CASE_RE.search(clause) or _RENAL_CONTEXT_RE.search(clause)):
            continue
        if up == "MET" and _FALSE_MET_RE.search(clause):
            continue

        canonical = hgnc.resolve(up)
        if not canonical:
            continue

        # Context-sensitive genes (MET, KIT, RET, ATM, APC, AR, etc.) and 2-letter genes:
        # require uppercase in source text AND either a specific variant or tight molecular keyword
        if (canonical in CONTEXT_SENSITIVE_GENES or len(canonical) <= 2) and not is_specific_variant:
            # Must appear uppercase in the raw token (e.g. 'MET', 'C-MET', not 'Met')
            if not any(ch.isupper() for ch in part) or (part[0].isupper() and part[1:].islower()):
                continue
            window = clause[max(0, match_start - 25) : min(len(clause), match_end + 30)]
            if not re.search(
                r"\b(?:mutation|mutated|mutant|alteration|amplification|amplified|fusion|"
                r"rearrangement|translocation|skipping|exon|codon|deletion|insertion|variant|"
                r"activating|oncogenic|pathogenic|germline|somatic|wild[- ]?type|deficien)\b",
                window,
                re.IGNORECASE,
            ):
                continue

        if canonical not in resolved:
            resolved.append(canonical)
    return resolved


def _expand_multi_aa_variant(mut_token: str) -> list[str]:
    """Expand 'V600E/K' -> ['V600E', 'V600K'] or single 'p.Val600Glu' -> ['V600E']."""
    if "/" in mut_token:
        m = re.match(r"^(?:p\.)?([ACDEFGHIKLMNPQRSTVWY])(\d{1,5})([ACDEFGHIKLMNPQRSTVWY\*](?:/[ACDEFGHIKLMNPQRSTVWY\*])+)$", mut_token)
        if m:
            ref1, pos, alts = m.group(1), m.group(2), m.group(3)
            return [f"{ref1}{pos}{alt}" for alt in alts.split("/")]
    norm = normalize_protein_change(mut_token)
    return [norm] if norm else []


def extract_trial_criteria(
    trial_row: dict[str, Any],
    hgnc: HgncLookup,
    *,
    parser_version: str = PARSER_VERSION,
) -> list[dict[str, str]]:
    """Extract all normalized mutation/gene criteria rows from a single unified trial record."""
    registry = str(trial_row.get("registry") or "ctgov")
    trial_id = str(trial_row.get("trial_id") or "")
    if not trial_id:
        return []

    text_blocks: list[tuple[str, str]] = []
    elig = str(trial_row.get("eligibility_criteria") or "")
    if elig:
        text_blocks.extend(split_eligibility_sections(elig))

    for field_name in ("brief_title", "keywords", "brief_summary"):
        val = str(trial_row.get(field_name) or "").strip()
        if val:
            text_blocks.append((field_name, val))

    # Deduplicate by (match_level, gene, variant_key, polarity), preferring eligibility over title/summary
    seen: dict[tuple[str, str, str, str], dict[str, str]] = {}

    def _add(
        *,
        match_level: str,
        gene: str,
        variant_key: str,
        variant_display: str,
        polarity: str,
        source_field: str,
        snippet: str,
    ) -> None:
        key = (match_level, gene, variant_key, polarity)
        if key in seen:
            # Prefer eligibility_inclusion / eligibility_exclusion over title/summary
            if seen[key]["source_field"].startswith("eligibility_") or not source_field.startswith("eligibility_"):
                return
        seen[key] = {
            "registry": registry,
            "trial_id": trial_id,
            "match_level": match_level,
            "gene": gene,
            "variant_key": variant_key,
            "variant_display": variant_display,
            "polarity": polarity,
            "source_field": source_field,
            "matched_snippet": snippet,
            "parser_version": parser_version,
        }

    for section, body in text_blocks:
        for clause in _split_clauses(body):
            if not _CLAUSE_HAS_BIOMARKER_RE.search(clause):
                continue

            # 1. dbSNP rsIDs
            for m in _RSID_RE.finditer(clause):
                rsid = m.group(1).lower()
                polarity = _determine_polarity(section, clause, m.start(), m.end())
                _add(
                    match_level="rsid",
                    gene="",
                    variant_key=rsid,
                    variant_display=rsid,
                    polarity=polarity,
                    source_field=section,
                    snippet=_make_snippet(clause, m.start(), m.end()),
                )

            # 2. Gene + specific protein change(s) (e.g., BRAF V600E, BRAF V600E/K, BRAF p.Val600Glu)
            for m in _GENE_PROTEIN_RE.finditer(clause):
                genes = _resolve_genes(
                    m.group("gene"), clause, m.start(), m.end(), hgnc, is_specific_variant=True
                )
                if not genes:
                    continue
                variants = _expand_multi_aa_variant(m.group("mut"))
                if not variants:
                    continue
                polarity = _determine_polarity(section, clause, m.start(), m.end())
                snippet = _make_snippet(clause, m.start(), m.end())
                for g in genes:
                    for v in variants:
                        _add(
                            match_level="exact_variant",
                            gene=g,
                            variant_key=f"{g}:{v}",
                            variant_display=f"{g} {v}",
                            polarity=polarity,
                            source_field=section,
                            snippet=snippet,
                        )

            # 2b. Gene + codon AA (e.g., "BRAF V600 mutation")
            for m in _GENE_CODON_AA_RE.finditer(clause):
                genes = _resolve_genes(
                    m.group("gene"), clause, m.start(), m.end(), hgnc, is_specific_variant=True
                )
                if not genes:
                    continue
                codon_raw = m.group("codon").replace("p.", "")
                codon = protein_to_codon(codon_raw)
                if not codon:
                    continue
                polarity = _determine_polarity(section, clause, m.start(), m.end())
                snippet = _make_snippet(clause, m.start(), m.end())
                for g in genes:
                    _add(
                        match_level="codon_exon",
                        gene=g,
                        variant_key=f"{g}:{codon}",
                        variant_display=f"{g} {codon}",
                        polarity=polarity,
                        source_field=section,
                        snippet=snippet,
                    )

            # 2c. Gene + numeric codon (e.g., "KRAS codon 12/13")
            for m in _GENE_CODON_NUM_RE.finditer(clause):
                genes = _resolve_genes(
                    m.group("gene"), clause, m.start(), m.end(), hgnc, is_specific_variant=True
                )
                if not genes:
                    continue
                nums = [m.group("num")]
                if m.group("num2"):
                    nums.append(m.group("num2"))
                polarity = _determine_polarity(section, clause, m.start(), m.end())
                snippet = _make_snippet(clause, m.start(), m.end())
                for g in genes:
                    for num in nums:
                        _add(
                            match_level="codon_exon",
                            gene=g,
                            variant_key=f"{g}:CODON{num}",
                            variant_display=f"{g} codon {num}",
                            polarity=polarity,
                            source_field=section,
                            snippet=snippet,
                        )

            # 3. Gene + cDNA HGVS (e.g., "BRAF c.1799T>A")
            for m in _GENE_CDNA_RE.finditer(clause):
                genes = _resolve_genes(
                    m.group("gene"), clause, m.start(), m.end(), hgnc, is_specific_variant=True
                )
                if not genes:
                    continue
                cdna = normalize_cdna_change(m.group("cdna"))
                if not cdna:
                    continue
                polarity = _determine_polarity(section, clause, m.start(), m.end())
                snippet = _make_snippet(clause, m.start(), m.end())
                for g in genes:
                    _add(
                        match_level="exact_variant",
                        gene=g,
                        variant_key=f"{g}:{cdna}",
                        variant_display=f"{g} {cdna}",
                        polarity=polarity,
                        source_field=section,
                        snippet=snippet,
                    )

            # 4. Gene + exon alteration (e.g., "EGFR exon 19 deletion", "MET exon 14 skipping")
            for m in _GENE_EXON_RE.finditer(clause):
                genes = _resolve_genes(
                    m.group("gene"), clause, m.start(), m.end(), hgnc, is_specific_variant=True
                )
                if not genes:
                    continue
                exnum = m.group("exnum") or m.group("exshort")
                exkind = (m.group("exkind") or "").strip().lower()
                polarity = _determine_polarity(section, clause, m.start(), m.end())
                snippet = _make_snippet(clause, m.start(), m.end())
                display_suffix = f"exon {exnum} {exkind}".strip()
                for g in genes:
                    _add(
                        match_level="codon_exon",
                        gene=g,
                        variant_key=f"{g}:EXON{exnum}",
                        variant_display=f"{g} {display_suffix}",
                        polarity=polarity,
                        source_field=section,
                        snippet=snippet,
                    )

            # 5. Gene-level alteration mentions ("BRCA1/2 mutation", "ALK fusion", "mutated TP53")
            for pattern in (_GENE_AFTER_ALT_RE, _ALT_BEFORE_GENE_RE):
                for m in pattern.finditer(clause):
                    genes = _resolve_genes(
                        m.group("gene"),
                        clause,
                        m.start(),
                        m.end(),
                        hgnc,
                        is_specific_variant=False,
                    )
                    if not genes:
                        continue
                    polarity = _determine_polarity(section, clause, m.start(), m.end())
                    snippet = _make_snippet(clause, m.start(), m.end())
                    kw = m.group("kw").strip().lower()
                    for g in genes:
                        _add(
                            match_level="gene_level",
                            gene=g,
                            variant_key=g,
                            variant_display=f"{g} ({kw})",
                            polarity=polarity,
                            source_field=section,
                            snippet=snippet,
                        )

    # Drop redundant 'mentioned' rows when the same criterion is already captured as inclusion/exclusion
    elig_keys = {
        (ml, g, vk)
        for (ml, g, vk, pol) in seen
        if pol in ("inclusion", "exclusion")
    }
    return [
        row
        for (ml, g, vk, pol), row in seen.items()
        if not (pol == "mentioned" and (ml, g, vk) in elig_keys)
    ]


def build_trial_criteria_index(
    paths: DataPaths,
    *,
    batch_size: int = 20_000,
) -> dict[str, Any]:
    """Scan all synced trials Parquet files locally and build trial_criteria.parquet."""
    paths.ensure_dirs()
    trial_files = sorted(paths.trials_dir.glob("*.parquet"))
    if not trial_files:
        raise FileNotFoundError(
            f"No synced trial Parquet files found in {paths.trials_dir}. Run `vcf-join sync` first."
        )

    hgnc = load_hgnc_lookup(paths.hgnc_parquet if paths.hgnc_parquet.exists() else None)

    out_path = paths.trial_criteria_parquet
    tmp_path = out_path.with_suffix(".parquet.tmp")

    total_trials = 0
    trials_with_criteria = 0
    total_criteria = 0

    writer = pq.ParquetWriter(tmp_path, TRIAL_CRITERIA_SCHEMA, compression="zstd")
    try:
        out_batch: list[dict[str, str]] = []
        read_cols = [
            "registry",
            "trial_id",
            "brief_title",
            "keywords",
            "brief_summary",
            "eligibility_criteria",
        ]
        for tf in trial_files:
            pf = pq.ParquetFile(tf)
            for rg_batch in pf.iter_batches(batch_size=2000, columns=read_cols):
                for row in rg_batch.to_pylist():
                    total_trials += 1
                    extracted = extract_trial_criteria(row, hgnc)
                    if extracted:
                        trials_with_criteria += 1
                        out_batch.extend(extracted)
                        total_criteria += len(extracted)
                    if len(out_batch) >= batch_size:
                        writer.write_table(pa.Table.from_pylist(out_batch, schema=TRIAL_CRITERIA_SCHEMA))
                        out_batch.clear()
        if out_batch:
            writer.write_table(pa.Table.from_pylist(out_batch, schema=TRIAL_CRITERIA_SCHEMA))
        elif total_criteria == 0:
            writer.write_table(pa.Table.from_pylist([], schema=TRIAL_CRITERIA_SCHEMA))
    finally:
        writer.close()

    os.replace(tmp_path, out_path)

    meta = {
        "parser_version": PARSER_VERSION,
        "built_at": datetime.now(timezone.utc).isoformat(),
        "hgnc_synced": paths.hgnc_parquet.exists(),
        "trial_files": [f.name for f in trial_files],
        "total_trials_scanned": total_trials,
        "trials_with_genomic_criteria": trials_with_criteria,
        "total_criteria_rows": total_criteria,
    }
    tmp_meta = paths.index_meta_file.with_suffix(".json.tmp")
    tmp_meta.write_text(json.dumps(meta, indent=2, sort_keys=True), encoding="utf-8")
    os.replace(tmp_meta, paths.index_meta_file)
    return meta
