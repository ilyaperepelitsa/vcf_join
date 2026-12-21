"""Tests for offline DuckDB SQL join, ClinVar/CIViC enrichment, incremental VCF manifest, and ZERO-network privacy boundary."""

from __future__ import annotations

import ast
import csv
import socket
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from vcf_join.config import DataPaths
from vcf_join.extraction.extractor import build_trial_criteria_index
from vcf_join.offline.matcher import MatchOptions, run_offline_match
from vcf_join.references.civic import CIVIC_SCHEMA
from vcf_join.references.clinvar import CLINVAR_SCHEMA
from vcf_join.registries.base import TRIALS_SCHEMA


def _seed_local_trial_db(paths: DataPaths) -> None:
    paths.ensure_dirs()
    trials = [
        {
            "registry": "ctgov",
            "trial_id": "NCT00010001",
            "trial_url": "https://clinicaltrials.gov/study/NCT00010001",
            "brief_title": "BRAF V600E Targeted Melanoma Trial",
            "official_title": "",
            "overall_status": "RECRUITING",
            "study_type": "INTERVENTIONAL",
            "phases": "PHASE2",
            "conditions": "Melanoma",
            "keywords": "BRAF V600E",
            "interventions": "DRUG:Dabrafenib",
            "brief_summary": "",
            "eligibility_criteria": "Inclusion Criteria:\n1. Confirmed BRAF V600E mutation.\nExclusion Criteria:\n1. Presence of KRAS G12C mutation.",
            "sex": "ALL",
            "minimum_age": "18 Years",
            "maximum_age": "",
            "countries": "United States",
            "start_date": "2025-01-01",
            "primary_completion_date": "2028-01-01",
            "last_update_post_date": "2026-06-01",
            "synced_at": "2026-06-02T00:00:00Z",
        },
        {
            "registry": "ctgov",
            "trial_id": "NCT00010002",
            "trial_url": "https://clinicaltrials.gov/study/NCT00010002",
            "brief_title": "EGFR Exon 19/21 NSCLC Trial",
            "official_title": "",
            "overall_status": "COMPLETED",
            "study_type": "INTERVENTIONAL",
            "phases": "PHASE3",
            "conditions": "Non-Small Cell Lung Cancer",
            "keywords": "EGFR",
            "interventions": "DRUG:Osimertinib",
            "brief_summary": "",
            "eligibility_criteria": "Inclusion Criteria:\n1. EGFR exon 21 mutation or EGFR L858R.\n2. KRAS wild-type.",
            "sex": "ALL",
            "minimum_age": "18 Years",
            "maximum_age": "",
            "countries": "Germany|United States",
            "start_date": "2022-01-01",
            "primary_completion_date": "2025-01-01",
            "last_update_post_date": "2026-05-01",
            "synced_at": "2026-06-02T00:00:00Z",
        },
    ]
    pq.write_table(pa.Table.from_pylist(trials, schema=TRIALS_SCHEMA), paths.registry_trials_parquet("ctgov"))
    build_trial_criteria_index(paths)

    # Seed tiny offline ClinVar GRCh38 + CIViC tables for unannotated coordinate test
    clinvar_rows = [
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
    ]
    pq.write_table(pa.Table.from_pylist(clinvar_rows, schema=CLINVAR_SCHEMA), paths.clinvar_parquet("grch38"))

    civic_rows = [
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
    ]
    pq.write_table(pa.Table.from_pylist(civic_rows, schema=CIVIC_SCHEMA), paths.civic_parquet)


def test_offline_enrichment_join_and_zero_network_boundary(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    paths = DataPaths.from_dir(tmp_path / "data")
    _seed_local_trial_db(paths)

    vcf_dir = tmp_path / "vcfs"
    vcf_dir.mkdir()
    # Completely UNANNOTATED raw GRCh38 VCF containing BRAF V600E coordinate only!
    (vcf_dir / "patient_raw.vcf").write_text(
        "##fileformat=VCFv4.2\n"
        "##reference=GRCh38\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPATIENT_A\n"
        "chr7\t140753336\t.\tA\tT\t99\tPASS\t.\tGT\t0/1\n",
        encoding="utf-8",
    )

    # HARD PRIVACY GUARD: forbid ALL socket creation during offline match!
    def _forbid_network(*args, **kwargs):
        raise RuntimeError("Network access is strictly forbidden during offline VCF matching!")

    monkeypatch.setattr(socket, "socket", _forbid_network)

    out_csv = tmp_path / "out" / "matches.csv"
    summary = run_offline_match(
        paths,
        MatchOptions(vcf_dir=vcf_dir, out_csv=out_csv, statuses=["RECRUITING"]),
    )

    assert summary.files_processed == 1
    assert summary.variants_enriched_offline == 1
    assert summary.matches_written == 1

    with open(out_csv, encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 1
    assert rows[0]["sample_id"] == "PATIENT_A"
    assert rows[0]["gene"] == "BRAF"
    assert rows[0]["hgvs_p"] == "V600E"
    assert rows[0]["match_level"] == "exact_variant"
    assert rows[0]["criteria_polarity"] == "inclusion"
    assert rows[0]["trial_id"] == "NCT00010001"


def test_incremental_vcf_directory_mode_and_exclusions(tmp_path: Path) -> None:
    paths = DataPaths.from_dir(tmp_path / "data")
    _seed_local_trial_db(paths)

    vcf_dir = tmp_path / "vcfs"
    vcf_dir.mkdir()
    (vcf_dir / "pt1.vcf").write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPT1\n"
        "chr12\t25245350\t.\tC\tA\t99\tPASS\tGENE=KRAS;HGVSP=p.Gly12Cys\tGT\t0/1\n",
        encoding="utf-8",
    )

    out1 = tmp_path / "run1.csv"
    # KRAS G12C appears ONLY in exclusion criteria of NCT00010001 and KRAS wild-type of NCT00010002
    s1 = run_offline_match(paths, MatchOptions(vcf_dir=vcf_dir, out_csv=out1, incremental=True, include_exclusions=False))
    assert s1.files_processed == 1
    assert s1.matches_written == 0  # Excluded mutations are NOT mistakenly matched as inclusions!

    # Same directory with --incremental: skips pt1.vcf!
    out2 = tmp_path / "run2.csv"
    s2 = run_offline_match(paths, MatchOptions(vcf_dir=vcf_dir, out_csv=out2, incremental=True))
    assert s2.files_processed == 0
    assert s2.files_skipped_incremental == 1

    # Drop a brand-new VCF file into the directory: ONLY the new file is processed!
    (vcf_dir / "pt2.vcf").write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPT2\n"
        "chr7\t55181382\t.\tG\tT\t99\tPASS\tGENE=EGFR;HGVSP=p.Leu858Arg\tGT\t0/1\n",
        encoding="utf-8",
    )
    out3 = tmp_path / "run3.csv"
    s3 = run_offline_match(paths, MatchOptions(vcf_dir=vcf_dir, out_csv=out3, incremental=True))
    assert s3.files_discovered == 2
    assert s3.files_processed == 1
    assert s3.files_skipped_incremental == 1
    assert s3.processed_filenames == ["pt2.vcf"]
    assert s3.matches_written == 1

    # Non-incremental with include_exclusions=True exposes the KRAS exclusion matches explicitly
    out4 = tmp_path / "run4.csv"
    s4 = run_offline_match(paths, MatchOptions(vcf_dir=vcf_dir, out_csv=out4, incremental=False, include_exclusions=True))
    with open(out4, encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    kras_rows = [r for r in rows if r["gene"] == "KRAS"]
    assert len(kras_rows) >= 1
    assert all(r["criteria_polarity"] == "exclusion" for r in kras_rows)


def test_offline_package_has_zero_network_imports() -> None:
    """Static AST audit guaranteeing vcf_join.offline never imports HTTP/network modules."""
    offline_dir = Path(__file__).resolve().parents[1] / "src" / "vcf_join" / "offline"
    forbidden = {"httpx", "requests", "urllib", "http", "socket", "aiohttp", "ftplib"}
    for py_file in offline_dir.glob("*.py"):
        tree = ast.parse(py_file.read_text(encoding="utf-8"), filename=str(py_file))
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    top = alias.name.split(".")[0]
                    assert top not in forbidden, f"{py_file.name} imports forbidden module {top}"
            elif isinstance(node, ast.ImportFrom) and node.module:
                top = node.module.split(".")[0]
                assert top not in forbidden, f"{py_file.name} imports forbidden module {top}"
