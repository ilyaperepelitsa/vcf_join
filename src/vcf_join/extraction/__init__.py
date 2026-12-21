"""Deterministic extraction of normalized gene & mutation criteria from trial text."""

from vcf_join.extraction.extractor import (
    TRIAL_CRITERIA_SCHEMA,
    build_trial_criteria_index,
    extract_trial_criteria,
)
from vcf_join.extraction.normalizer import (
    normalize_cdna_change,
    normalize_protein_change,
    protein_to_codon,
)

__all__ = [
    "TRIAL_CRITERIA_SCHEMA",
    "build_trial_criteria_index",
    "extract_trial_criteria",
    "normalize_cdna_change",
    "normalize_protein_change",
    "protein_to_codon",
]
