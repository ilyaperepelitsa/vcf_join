"""Golden-set tests for deterministic trial mutation extraction (zero LLMs)."""

from __future__ import annotations

from vcf_join.extraction.extractor import extract_trial_criteria
from vcf_join.extraction.normalizer import normalize_cdna_change, normalize_protein_change
from vcf_join.references.hgnc import load_hgnc_lookup


def test_hgvs_normalizers() -> None:
    assert normalize_protein_change("p.Val600Glu") == "V600E"
    assert normalize_protein_change("NP_004324.2:p.Val600Glu") == "V600E"
    assert normalize_protein_change("V600E") == "V600E"
    assert normalize_protein_change("p.Arg248Ter") == "R248*"
    assert normalize_protein_change("p.Gly12Cys") == "G12C"
    assert normalize_cdna_change("NM_004333.4:c.1799T>A") == "c.1799T>A"


def test_extracts_variants_exons_rsids_and_polarities() -> None:
    hgnc = load_hgnc_lookup(None)
    trial = {
        "registry": "ctgov",
        "trial_id": "NCT99990001",
        "brief_title": "Targeted Therapy for BRAF V600E/K and EGFR Exon 19 Deletion Solid Tumors",
        "keywords": "rs113488022",
        "brief_summary": "",
        "eligibility_criteria": (
            "Inclusion Criteria:\n"
            "1. Documented BRAF V600E/K mutation or BRAF c.1799T>A variant.\n"
            "2. EGFR exon 19 deletion or MET exon 14 skipping alteration.\n"
            "3. Germline BRCA1/2 mutation or HER2 amplification.\n"
            "4. Must have KRAS wild-type tumor.\n"
            "5. No known ALK rearrangement.\n\n"
            "Exclusion Criteria:\n"
            "1. Presence of NRAS Q61K mutation.\n"
            "2. Patients without PIK3CA H1047R mutation are excluded.\n"
        ),
    }

    rows = extract_trial_criteria(trial, hgnc)
    keys = {(r["match_level"], r["variant_key"], r["polarity"]) for r in rows}

    # Positive inclusions
    assert ("exact_variant", "BRAF:V600E", "inclusion") in keys
    assert ("exact_variant", "BRAF:V600K", "inclusion") in keys
    assert ("exact_variant", "BRAF:c.1799T>A", "inclusion") in keys
    assert ("codon_exon", "EGFR:EXON19", "inclusion") in keys
    assert ("codon_exon", "MET:EXON14", "inclusion") in keys
    assert ("gene_level", "BRCA1", "inclusion") in keys
    assert ("gene_level", "BRCA2", "inclusion") in keys
    assert ("gene_level", "ERBB2", "inclusion") in keys  # HER2 -> ERBB2
    assert ("rsid", "rs113488022", "mentioned") in keys

    # Negated inclusions -> tagged as exclusion!
    assert ("gene_level", "KRAS", "exclusion") in keys
    assert ("gene_level", "ALK", "exclusion") in keys

    # Explicit exclusion section -> tagged as exclusion!
    assert ("exact_variant", "NRAS:Q61K", "exclusion") in keys

    # Double negative in exclusion section ("without PIK3CA H1047R") -> inclusion!
    assert ("exact_variant", "PIK3CA:H1047R", "inclusion") in keys


def test_rejects_clinical_false_positives() -> None:
    hgnc = load_hgnc_lookup(None)
    trial = {
        "registry": "ctgov",
        "trial_id": "NCT99990002",
        "brief_title": "Phase II Study of Drug X BID in ALL Patients",
        "keywords": "ECOG, RECIST, Phase II",
        "brief_summary": "Patients who met all inclusion criteria and had eGFR >= 60 mL/min.",
        "eligibility_criteria": (
            "Inclusion Criteria:\n"
            "1. Patients who MET the inclusion criteria and signed consent.\n"
            "2. Adequate renal function defined as eGFR >= 60 mL/min/1.73m2.\n"
            "3. ECOG performance status 0 or 1; dosing BID PO.\n"
            "4. Negative HIV, HBV, HCV, and TB tests; normal AST and ALT.\n"
            "5. Study kit provided at baseline; ATM card not required.\n"
        ),
    }

    rows = extract_trial_criteria(trial, hgnc)
    assert rows == [], f"Expected zero false positives, got: {rows}"


def test_codon_only_and_multi_gene_rules() -> None:
    hgnc = load_hgnc_lookup(None)
    trial = {
        "registry": "ctgov",
        "trial_id": "NCT99990003",
        "brief_title": "BRAF V600 and KRAS Codon 12/13 Trial",
        "keywords": "",
        "brief_summary": "",
        "eligibility_criteria": (
            "Inclusion Criteria:\n"
            "1. Tumor harbors a BRAF V600 mutation.\n"
            "2. KRAS codon 12/13 mutant colorectal cancer.\n"
            "3. NTRK1/2/3 fusion positive solid tumor.\n"
        ),
    }
    rows = extract_trial_criteria(trial, hgnc)
    keys = {(r["match_level"], r["variant_key"], r["polarity"]) for r in rows}
    assert ("codon_exon", "BRAF:V600", "inclusion") in keys
    assert ("codon_exon", "KRAS:CODON12", "inclusion") in keys
    assert ("codon_exon", "KRAS:CODON13", "inclusion") in keys
    assert ("gene_level", "NTRK1", "inclusion") in keys
    assert ("gene_level", "NTRK2", "inclusion") in keys
    assert ("gene_level", "NTRK3", "inclusion") in keys


def test_exclusion_not_required_testing_stays_exclusion() -> None:
    """Regression test from live NCT07217301: 'testing is not required: BRAF V600E' in Exclusion must stay exclusion."""
    hgnc = load_hgnc_lookup(None)
    trial = {
        "registry": "ctgov",
        "trial_id": "NCT07217301",
        "brief_title": "NSCLC Study",
        "keywords": "",
        "brief_summary": "",
        "eligibility_criteria": (
            "Exclusion Criteria:\n"
            "1. Driver gene mutations listed here are excluded if known to be present, "
            "but routine testing for these or other known actionable genomic alterations "
            "is not required: BRAF V600E mutation.\n"
        ),
    }
    rows = extract_trial_criteria(trial, hgnc)
    keys = {(r["match_level"], r["variant_key"], r["polarity"]) for r in rows}
    assert ("exact_variant", "BRAF:V600E", "exclusion") in keys
    assert ("exact_variant", "BRAF:V600E", "inclusion") not in keys


def test_shorthand_exons_multi_aa_and_clinical_aliases() -> None:
    hgnc = load_hgnc_lookup(None)
    trial = {
        "registry": "ctgov",
        "trial_id": "NCT99990009",
        "brief_title": "Shorthand Biomarker Eligibility",
        "keywords": "",
        "brief_summary": "",
        "eligibility_criteria": (
            "Inclusion Criteria:\n"
            "1. EGFR ex19del or ERBB2 ex20ins activating mutation.\n"
            "2. KRAS G12C/D/V mutation or BRAF p.Val600Glu variant.\n"
            "3. HER-2 amplification, c-MET amplification, or K-RAS mutation.\n"
        ),
    }
    rows = extract_trial_criteria(trial, hgnc)
    keys = {(r["match_level"], r["variant_key"], r["polarity"]) for r in rows}
    assert ("codon_exon", "EGFR:EXON19", "inclusion") in keys
    assert ("codon_exon", "ERBB2:EXON20", "inclusion") in keys
    assert ("exact_variant", "KRAS:G12C", "inclusion") in keys
    assert ("exact_variant", "KRAS:G12D", "inclusion") in keys
    assert ("exact_variant", "KRAS:G12V", "inclusion") in keys
    assert ("exact_variant", "BRAF:V600E", "inclusion") in keys
    assert ("gene_level", "ERBB2", "inclusion") in keys
    assert ("gene_level", "MET", "inclusion") in keys
    assert ("gene_level", "KRAS", "inclusion") in keys


