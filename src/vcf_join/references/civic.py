"""CIViC nightly variant summaries downloader (CC0 public domain) -> Parquet."""

from __future__ import annotations

import csv
import io
import os
import re

import httpx
import pyarrow as pa
import pyarrow.parquet as pq

from vcf_join.config import DEFAULT_USER_AGENT, DataPaths

CIVIC_VARIANTS_URL = "https://civicdb.org/downloads/nightly/nightly-VariantSummaries.tsv"

CIVIC_SCHEMA = pa.schema(
    [
        ("variant_id", pa.string()),
        ("gene", pa.string()),
        ("variant", pa.string()),
        ("variant_types", pa.string()),
        ("chrom", pa.string()),
        ("pos", pa.int64()),
        ("ref", pa.string()),
        ("alt", pa.string()),
        ("reference_build", pa.string()),
        ("rsid", pa.string()),
        ("clinvar_id", pa.string()),
        ("hgvs_descriptions", pa.string()),
        ("variant_aliases", pa.string()),
    ]
)

_RSID_RE = re.compile(r"\b(rs\d+)\b", re.IGNORECASE)


def _normalize_chrom(raw: str) -> str:
    c = raw.strip()
    if c.lower().startswith("chr"):
        c = c[3:]
    return c.upper()


def parse_civic_tsv(text: str) -> pa.Table:
    """Parse CIViC nightly-VariantSummaries.tsv into an Arrow table."""
    reader = csv.DictReader(io.StringIO(text), delimiter="\t")
    rows: list[dict[str, object]] = []
    for row in reader:
        gene = (row.get("gene") or "").strip().upper()
        variant = (row.get("variant") or "").strip()
        if not gene or not variant:
            continue

        chrom = _normalize_chrom(row.get("chromosome") or "")
        start_raw = (row.get("start") or "").strip()
        pos = int(start_raw) if start_raw.isdigit() else None
        ref = (row.get("reference_bases") or "").strip().upper()
        alt = (row.get("variant_bases") or "").strip().upper()
        build = (row.get("reference_build") or "").strip()

        aliases = (row.get("variant_aliases") or "").strip()
        hgvs = (row.get("hgvs_descriptions") or "").strip()
        rs_match = _RSID_RE.search(aliases) or _RSID_RE.search(hgvs)
        rsid = rs_match.group(1).lower() if rs_match else ""

        clinvar_ids = [
            c.strip()
            for c in (row.get("clinvar_ids") or "").split(",")
            if c.strip() and c.strip().upper() != "N/A"
        ]
        if not clinvar_ids:
            clinvar_ids = [""]

        for cid in clinvar_ids:
            rows.append(
                {
                    "variant_id": (row.get("variant_id") or "").strip(),
                    "gene": gene,
                    "variant": variant,
                    "variant_types": (row.get("variant_types") or "").strip(),
                    "chrom": chrom,
                    "pos": pos,
                    "ref": ref,
                    "alt": alt,
                    "reference_build": build,
                    "rsid": rsid,
                    "clinvar_id": cid,
                    "hgvs_descriptions": hgvs,
                    "variant_aliases": aliases,
                }
            )
    return pa.Table.from_pylist(rows, schema=CIVIC_SCHEMA)


def sync_civic(
    paths: DataPaths,
    *,
    url: str = CIVIC_VARIANTS_URL,
    http_client: httpx.Client | None = None,
) -> int:
    """Download CIViC nightly variants TSV (CC0) and store as local Parquet."""
    paths.ensure_dirs()
    own_client = http_client is None
    client = (
        httpx.Client(
            timeout=httpx.Timeout(60.0, connect=10.0),
            headers={"User-Agent": DEFAULT_USER_AGENT},
            follow_redirects=True,
        )
        if own_client
        else http_client
    )
    try:
        resp = client.get(url)
        resp.raise_for_status()
        table = parse_civic_tsv(resp.text)
    finally:
        if own_client:
            client.close()

    target = paths.civic_parquet
    tmp = target.with_suffix(".parquet.tmp")
    pq.write_table(table, tmp, compression="zstd")
    os.replace(tmp, target)
    return table.num_rows
