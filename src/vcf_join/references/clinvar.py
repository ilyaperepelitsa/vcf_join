"""NCBI ClinVar VCF (GRCh38 / GRCh37) streaming downloader -> compact offline Parquet."""

from __future__ import annotations

import gzip
import os
from pathlib import Path
from typing import Iterable

import httpx
import pyarrow as pa
import pyarrow.parquet as pq

from vcf_join.config import DEFAULT_USER_AGENT, DataPaths

CLINVAR_URLS = {
    "grch38": "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz",
    "grch37": "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh37/clinvar.vcf.gz",
}

CLINVAR_SCHEMA = pa.schema(
    [
        ("chrom", pa.string()),
        ("pos", pa.int64()),
        ("ref", pa.string()),
        ("alt", pa.string()),
        ("clinvar_id", pa.string()),
        ("rsid", pa.string()),
        ("gene", pa.string()),
        ("clnsig", pa.string()),
        ("clnhgvs", pa.string()),
        ("clndn", pa.string()),
        ("mc", pa.string()),
    ]
)


def _normalize_chrom(raw: str) -> str:
    c = raw.strip()
    if c.lower().startswith("chr"):
        c = c[3:]
    return c.upper()


def _parse_info(info_str: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for item in info_str.split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            out[k] = v
    return out


def iter_clinvar_rows(lines: Iterable[str]) -> Iterable[dict[str, object]]:
    """Stream-parse ClinVar VCF lines into compact coordinate lookup rows."""
    for line in lines:
        if not line or line.startswith("#"):
            continue
        parts = line.rstrip("\r\n").split("\t")
        if len(parts) < 8:
            continue
        chrom = _normalize_chrom(parts[0])
        try:
            pos = int(parts[1])
        except ValueError:
            continue
        clinvar_id = parts[2].strip()
        ref = parts[3].strip().upper()
        alt = parts[4].strip().upper()
        if not alt or alt == ".":
            continue

        info = _parse_info(parts[7])
        geneinfo = info.get("GENEINFO", "")
        gene = ""
        if geneinfo:
            # GENEINFO format: GENE1:123|GENE2:456
            gene = geneinfo.split("|", 1)[0].split(":", 1)[0].strip().upper()
        rs_num = info.get("RS", "").strip()
        rsid = f"rs{rs_num}" if rs_num and not rs_num.lower().startswith("rs") else rs_num.lower()
        clnsig = info.get("CLNSIG", "").strip()
        clnhgvs = info.get("CLNHGVS", "").strip()
        clndn = info.get("CLNDN", "").strip()
        mc = info.get("MC", "").strip()

        if not gene and not rsid:
            continue

        yield {
            "chrom": chrom,
            "pos": pos,
            "ref": ref,
            "alt": alt,
            "clinvar_id": clinvar_id,
            "rsid": rsid,
            "gene": gene,
            "clnsig": clnsig,
            "clnhgvs": clnhgvs,
            "clndn": clndn,
            "mc": mc,
        }


def parse_clinvar_vcf_to_parquet(
    vcf_path: Path,
    out_parquet: Path,
    *,
    batch_size: int = 100_000,
) -> int:
    """Stream a local ClinVar .vcf or .vcf.gz file into a compressed Parquet file."""
    out_parquet.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_parquet.with_suffix(".parquet.tmp")
    total = 0
    opener = gzip.open if str(vcf_path).endswith(".gz") else open

    writer = pq.ParquetWriter(tmp, CLINVAR_SCHEMA, compression="zstd")
    try:
        batch: list[dict[str, object]] = []
        with opener(vcf_path, "rt", encoding="utf-8", errors="replace") as fh:
            for row in iter_clinvar_rows(fh):
                batch.append(row)
                if len(batch) >= batch_size:
                    writer.write_table(pa.Table.from_pylist(batch, schema=CLINVAR_SCHEMA))
                    total += len(batch)
                    batch.clear()
        if batch:
            writer.write_table(pa.Table.from_pylist(batch, schema=CLINVAR_SCHEMA))
            total += len(batch)
    finally:
        writer.close()

    os.replace(tmp, out_parquet)
    return total


def sync_clinvar(
    paths: DataPaths,
    *,
    build: str = "grch38",
    url: str | None = None,
    keep_vcf: bool = False,
    on_download_mb: object | None = None,
) -> int:
    """Download NCBI ClinVar VCF for GRCh38 or GRCh37 and convert to compact Parquet."""
    build_key = build.lower().strip()
    if build_key not in CLINVAR_URLS:
        raise ValueError(f"Unsupported ClinVar build '{build}'. Use 'grch38' or 'grch37'.")

    paths.ensure_dirs()
    download_url = url or CLINVAR_URLS[build_key]
    raw_vcf = paths.references_dir / f"clinvar_{build_key}.vcf.gz"
    tmp_vcf = raw_vcf.with_suffix(".gz.tmp")

    with httpx.Client(
        timeout=httpx.Timeout(120.0, connect=15.0),
        headers={"User-Agent": DEFAULT_USER_AGENT},
        follow_redirects=True,
    ) as client:
        with client.stream("GET", download_url) as resp:
            resp.raise_for_status()
            total_bytes = int(resp.headers.get("Content-Length") or 0)
            downloaded = 0
            next_report = 25 * 1024 * 1024
            with open(tmp_vcf, "wb") as out_fh:
                for chunk in resp.iter_bytes(chunk_size=1024 * 1024):
                    out_fh.write(chunk)
                    downloaded += len(chunk)
                    if callable(on_download_mb) and downloaded >= next_report:
                        on_download_mb(downloaded / (1024 * 1024), total_bytes / (1024 * 1024))
                        next_report += 25 * 1024 * 1024
    os.replace(tmp_vcf, raw_vcf)

    count = parse_clinvar_vcf_to_parquet(raw_vcf, paths.clinvar_parquet(build_key))
    if not keep_vcf:
        raw_vcf.unlink(missing_ok=True)
    return count
