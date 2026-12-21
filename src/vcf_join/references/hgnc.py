"""HGNC official human gene nomenclature downloader and Parquet loader."""

from __future__ import annotations

import csv
import io
import os
from dataclasses import dataclass
from pathlib import Path

import httpx
import pyarrow as pa
import pyarrow.parquet as pq

from vcf_join.config import DEFAULT_USER_AGENT, DataPaths

HGNC_URL = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"

HGNC_SCHEMA = pa.schema(
    [
        ("hgnc_id", pa.string()),
        ("symbol", pa.string()),
        ("name", pa.string()),
        ("locus_group", pa.string()),
        ("status", pa.string()),
        ("alias_symbols", pa.string()),
        ("prev_symbols", pa.string()),
        ("ensembl_gene_id", pa.string()),
        ("entrez_id", pa.string()),
    ]
)


def parse_hgnc_tsv(text: str) -> pa.Table:
    """Parse HGNC complete TSV into an Arrow table of Approved human genes."""
    reader = csv.DictReader(io.StringIO(text), delimiter="\t")
    rows: list[dict[str, str]] = []
    for row in reader:
        if (row.get("status") or "").strip() != "Approved":
            continue
        symbol = (row.get("symbol") or "").strip().upper()
        if not symbol:
            continue
        rows.append(
            {
                "hgnc_id": (row.get("hgnc_id") or "").strip(),
                "symbol": symbol,
                "name": (row.get("name") or "").strip(),
                "locus_group": (row.get("locus_group") or "").strip(),
                "status": "Approved",
                "alias_symbols": (row.get("alias_symbol") or "").strip().strip('"'),
                "prev_symbols": (row.get("prev_symbol") or "").strip().strip('"'),
                "ensembl_gene_id": (row.get("ensembl_gene_id") or "").strip(),
                "entrez_id": (row.get("entrez_id") or "").strip(),
            }
        )
    return pa.Table.from_pylist(rows, schema=HGNC_SCHEMA)


def sync_hgnc(
    paths: DataPaths,
    *,
    url: str = HGNC_URL,
    http_client: httpx.Client | None = None,
) -> int:
    """Download HGNC complete gene set and save as local Parquet."""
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
        table = parse_hgnc_tsv(resp.text)
    finally:
        if own_client:
            client.close()

    target = paths.hgnc_parquet
    tmp = target.with_suffix(".parquet.tmp")
    pq.write_table(table, tmp, compression="zstd")
    os.replace(tmp, target)
    return table.num_rows


@dataclass(frozen=True)
class HgncLookup:
    """In-memory fast gene symbol & alias resolver."""

    approved_symbols: frozenset[str]
    alias_to_canonical: dict[str, str]

    def resolve(self, raw_symbol: str) -> str | None:
        sym = raw_symbol.strip().upper()
        if not sym:
            return None
        if sym in self.approved_symbols:
            return sym
        return self.alias_to_canonical.get(sym)


# Built-in fallback core clinical/oncology gene dictionary (used only if hgnc.parquet hasn't been synced yet)
FALLBACK_CORE_GENES: dict[str, tuple[str, ...]] = {
    "ABL1": ("ABL",),
    "AKT1": (),
    "ALK": (),
    "APC": (),
    "AR": (),
    "ARID1A": (),
    "ATM": (),
    "ATR": (),
    "BARD1": (),
    "BCL2": (),
    "BRAF": (),
    "BRCA1": (),
    "BRCA2": (),
    "BRIP1": (),
    "BTK": (),
    "CCND1": (),
    "CDK4": (),
    "CDK6": (),
    "CDK12": (),
    "CDKN2A": ("P16",),
    "CFTR": (),
    "CHEK2": (),
    "CTNNB1": (),
    "DDR2": (),
    "EGFR": ("ERBB1", "HER1"),
    "ERBB2": ("HER2", "NEU"),
    "ERBB3": ("HER3",),
    "ESR1": (),
    "EZH2": (),
    "FGFR1": (),
    "FGFR2": (),
    "FGFR3": (),
    "FGFR4": (),
    "FLT3": (),
    "GNA11": (),
    "GNAQ": (),
    "HRAS": (),
    "IDH1": (),
    "IDH2": (),
    "JAK2": (),
    "KDR": ("VEGFR2",),
    "KIT": ("C-KIT", "CKIT"),
    "KRAS": ("K-RAS",),
    "MAP2K1": ("MEK1",),
    "MAP2K2": ("MEK2",),
    "MDM2": (),
    "MET": ("C-MET", "CMET"),
    "MLH1": (),
    "MSH2": (),
    "MSH6": (),
    "MTOR": (),
    "MYC": ("C-MYC",),
    "MYCN": (),
    "NF1": (),
    "NF2": (),
    "NOTCH1": (),
    "NPM1": (),
    "NRAS": ("N-RAS",),
    "NRG1": (),
    "NTRK1": (),
    "NTRK2": (),
    "NTRK3": (),
    "PALB2": (),
    "PDGFRA": (),
    "PIK3CA": (),
    "PMS2": (),
    "POLE": (),
    "PTEN": (),
    "RAD51C": (),
    "RAD51D": (),
    "RAF1": (),
    "RB1": (),
    "RET": (),
    "ROS1": (),
    "SF3B1": (),
    "SMAD4": (),
    "SMARCA4": (),
    "SMO": (),
    "STK11": ("LKB1",),
    "TERT": (),
    "TP53": ("P53",),
    "TSC1": (),
    "TSC2": (),
    "VHL": (),
}

# Well-known clinical aliases whose clinical usage is unambiguous even when HGNC lists multiple matches
CLINICAL_ALIAS_OVERRIDES: dict[str, str] = {
    "HER2": "ERBB2",
    "HER-2": "ERBB2",
    "HER1": "EGFR",
    "HER3": "ERBB3",
    "C-KIT": "KIT",
    "CKIT": "KIT",
    "C-MET": "MET",
    "CMET": "MET",
    "K-RAS": "KRAS",
    "N-RAS": "NRAS",
    "H-RAS": "HRAS",
    "P53": "TP53",
    "MEK1": "MAP2K1",
    "MEK2": "MAP2K2",
    "LKB1": "STK11",
    "VEGFR2": "KDR",
    "PD-L1": "CD274",
    "PDL1": "CD274",
    "BRCA1/2": "BRCA1",  # handled specially in extractor too
}


def load_hgnc_lookup(hgnc_parquet: Path | None = None) -> HgncLookup:
    """Load HGNC approved symbols and unambiguous aliases from local Parquet (or core fallback)."""
    approved: set[str] = set()
    alias_counts: dict[str, list[str]] = {}

    if hgnc_parquet is not None and hgnc_parquet.exists():
        table = pq.read_table(
            hgnc_parquet,
            columns=["symbol", "alias_symbols", "prev_symbols"],
        )
        for row in table.to_pylist():
            sym = (row.get("symbol") or "").strip().upper()
            if not sym:
                continue
            approved.add(sym)
            for col in ("prev_symbols", "alias_symbols"):
                raw = (row.get(col) or "").strip()
                if not raw:
                    continue
                for alias in raw.split("|"):
                    a = alias.strip().upper()
                    if a and a != sym and len(a) >= 3:
                        alias_counts.setdefault(a, []).append(sym)
    else:
        for sym, aliases in FALLBACK_CORE_GENES.items():
            approved.add(sym)
            for a in aliases:
                alias_counts.setdefault(a.upper(), []).append(sym)

    # Only keep unambiguous aliases (not colliding with an approved symbol or multiple genes)
    alias_map: dict[str, str] = {}
    for alias, targets in alias_counts.items():
        if alias in approved:
            continue
        unique_targets = sorted(set(targets))
        if len(unique_targets) == 1:
            alias_map[alias] = unique_targets[0]

    for alias, target in CLINICAL_ALIAS_OVERRIDES.items():
        if target in approved or not approved:
            alias_map[alias] = target

    return HgncLookup(approved_symbols=frozenset(approved), alias_to_canonical=alias_map)
