"""Self-contained zero-internet demo of the vcf_join offline pipeline.

Usage:
    python examples/run_demo.py
"""

from __future__ import annotations

import csv
import json
import tempfile
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

from vcf_join.config import DataPaths
from vcf_join.extraction.extractor import build_trial_criteria_index
from vcf_join.offline.matcher import MatchOptions, run_offline_match
from vcf_join.references.civic import CIVIC_SCHEMA
from vcf_join.references.clinvar import CLINVAR_SCHEMA
from vcf_join.registries.base import TRIALS_SCHEMA
from vcf_join.registries.ctgov import normalize_ctgov_study

EXAMPLES_DIR = Path(__file__).resolve().parent


def run_demo(work_dir: Path | None = None) -> tuple[Path, list[dict[str, str]]]:
    """Run the complete offline pipeline against bundled synthetic fixtures (zero network calls)."""
    root = work_dir or Path(tempfile.mkdtemp(prefix="vcf_join_demo_"))
    paths = DataPaths.from_dir(root / "data")
    paths.ensure_dirs()

    # 1. Load bundled ClinicalTrials.gov v2 fixture JSON -> local Parquet
    payload = json.loads((EXAMPLES_DIR / "sample_trials.json").read_text(encoding="utf-8"))
    rows = [normalize_ctgov_study(s, "2026-12-20T00:00:00+00:00") for s in payload["studies"]]
    pq.write_table(pa.Table.from_pylist(rows, schema=TRIALS_SCHEMA), paths.registry_trials_parquet("ctgov"))

    # 2. Seed miniature offline ClinVar GRCh38 + CIViC reference tables for raw coordinate lookup
    pq.write_table(
        pa.Table.from_pylist(
            [
                {
                    "chrom": "7",
                    "pos": 140753336,
                    "ref": "A",
                    "alt": "T",
                    "clinvar_id": "13961",
                    "rsid": "rs113488022",
                    "gene": "BRAF",
                    "clnsig": "Pathogenic",
                    "clnhgvs": "NC_000007.14:g.140753336A>T",
                    "clndn": "Melanoma",
                    "mc": "SO:0001583|missense_variant",
                }
            ],
            schema=CLINVAR_SCHEMA,
        ),
        paths.clinvar_parquet("grch38"),
    )
    pq.write_table(
        pa.Table.from_pylist(
            [
                {
                    "variant_id": "12",
                    "gene": "BRAF",
                    "variant": "V600E",
                    "variant_types": "missense_variant",
                    "chrom": "7",
                    "pos": 140453136,
                    "ref": "A",
                    "alt": "T",
                    "reference_build": "GRCh37",
                    "rsid": "rs113488022",
                    "clinvar_id": "13961",
                    "hgvs_descriptions": "NP_004324.2:p.Val600Glu",
                    "variant_aliases": "RS113488022",
                }
            ],
            schema=CIVIC_SCHEMA,
        ),
        paths.civic_parquet,
    )

    # 3. Build deterministic mutation criteria index (offline, zero LLMs)
    idx_meta = build_trial_criteria_index(paths)
    print(
        f"Indexed {idx_meta['total_trials_scanned']} trials -> "
        f"{idx_meta['total_criteria_rows']} criteria across {idx_meta['trials_with_genomic_criteria']} trials."
    )

    # 4. Run strictly offline DuckDB join on examples/vcfs/
    out_csv = root / "demo_matches.csv"
    summary = run_offline_match(
        paths,
        MatchOptions(
            vcf_dir=EXAMPLES_DIR / "vcfs",
            out_csv=out_csv,
            pass_only=True,
            include_exclusions=False,
        ),
    )

    with open(out_csv, encoding="utf-8", newline="") as fh:
        matches = list(csv.DictReader(fh))

    print(
        f"\nOffline join finished: {summary.files_processed} VCFs, "
        f"{summary.variants_loaded} carrier variants ({summary.variants_enriched_offline} enriched offline) -> "
        f"{summary.matches_written} matches -> {out_csv}\n"
    )
    header = f"{'SAMPLE':<18} {'GENE':<7} {'VARIANT':<9} {'LEVEL':<14} {'POLARITY':<10} {'TRIAL':<12} {'STATUS':<18} {'CRITERION'}"
    print(header)
    print("-" * len(header))
    for m in matches:
        var = m["hgvs_p"] or m["hgvs_c"] or f"{m['chrom']}:{m['pos']}"
        print(
            f"{m['sample_id']:<18} {m['gene']:<7} {var:<9} {m['match_level']:<14} "
            f"{m['criteria_polarity']:<10} {m['trial_id']:<12} {m['trial_status']:<18} {m['matched_criterion']}"
        )
    return out_csv, matches


if __name__ == "__main__":
    run_demo()
