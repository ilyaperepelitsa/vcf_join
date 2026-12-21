"""Shared pytest helpers and fixtures for vcf_join."""

from __future__ import annotations

import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from vcf_join.config import DataPaths
from vcf_join.extraction.extractor import build_trial_criteria_index
from vcf_join.references.civic import CIVIC_SCHEMA
from vcf_join.references.clinvar import CLINVAR_SCHEMA
from vcf_join.registries.base import TRIALS_SCHEMA


def seed_local_trial_db(paths: DataPaths) -> None:
    """Populate a miniature deterministic local Parquet DB for offline tests."""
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


@pytest.fixture
def seeded_data_paths(tmp_path):
    paths = DataPaths.from_dir(tmp_path / "data")
    seed_local_trial_db(paths)
    return paths
