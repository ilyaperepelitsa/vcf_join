# Examples & Open-Access Academic Test VCFs

All files in `examples/` are synthetic, zero-PHI fixtures safe for public testing.

## 1. Run the Zero-Internet Offline Demo

```bash
python examples/run_demo.py
```

This script:
1. Loads `examples/sample_trials.json` (5 representative ClinicalTrials.gov v2 JSON records, including an `eGFR` / `MET criteria` false-positive control study) into a temporary local Parquet database.
2. Indexes normalized mutation criteria deterministically (zero LLMs).
3. Runs the strictly offline DuckDB join across `examples/vcfs/`:
   - `sample_vep_grch38.vcf` — Ensembl VEP (`CSQ`), multi-sample tumor/normal (`NORMAL_CTRL` is `0/0` and automatically skipped; `LowQual` variant filtered by `PASS`-only; `KRAS G12C` excluded from `NCT90000001`/`NCT90000002` because it appears in exclusion / wild-type criteria).
   - `sample_mixed_grch38.vcf` — combines a completely **unannotated** `chr7:140753336 A>T` coordinate (resolved offline to `BRAF V600E` via local ClinVar + CIViC Parquet), a generic `INFO` `PIK3CA H1047R`, and an ANNOVAR-annotated `BRCA2` stopgain.

## 2. Testing Against Real Open-Access Academic VCFs

For larger realistic runs against live ClinicalTrials.gov Parquet data, you can download public, open-access research VCF datasets (no private/patient data):

```bash
# Public PCGR TCGA somatic cancer examples (GRCh37 & GRCh38, unannotated coordinates)
mkdir -p ./sample_public_vcfs
curl -fsSL https://raw.githubusercontent.com/sigven/pcgr/main/examples/T001-BRCA.grch37.vcf.gz -o ./sample_public_vcfs/T001-BRCA.grch37.vcf.gz
curl -fsSL https://raw.githubusercontent.com/sigven/pcgr/main/examples/T001-COAD.grch37.vcf.gz -o ./sample_public_vcfs/T001-COAD.grch37.vcf.gz

# Sync public references + recent ClinicalTrials.gov studies
vcf-join sync-refs --data-dir ./data
vcf-join sync --data-dir ./data --since 2026-11-01 --rate 0.5 --auto-index

# Match offline
vcf-join match --data-dir ./data --vcf-dir ./sample_public_vcfs --genome-build grch37 --out ./public_matches.csv
```

Other reputable open-access academic benchmark VCF sources:
- **SEQC2 (FDA MAQC-IV)** somatic tumor-normal reference callset (`HCC1395` / `HCC1395BL`)
- **NIST Genome in a Bottle (GIAB)** benchmark callsets (`NA12878` / `HG001`, `HG002`)
- **UMCCR `vcf_stuff`** public somatic test VCFs (`https://github.com/umccr/vcf_stuff/tree/master/tests/data`)
