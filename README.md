# vcf_join

**Privacy-first, offline VCF-to-clinical-trials SQL join pipeline** backed by local **Parquet** files and **DuckDB** — zero LLMs, zero cloud transfer of patient genomic files.

Built for medical research institutions where patient `.vcf` / `.vcf.gz` files must stay strictly local on institutional workstations (including air-gapped Windows machines).

---

## Privacy & Security Guarantee

`vcf_join` enforces a hard architectural boundary between **online public-data sync** and **offline patient-VCF matching**:

| Stage | Network access | Touches patient VCFs? | Uses LLMs? |
|---|---|---|---|
| `vcf-join sync` (public clinical trials) | ClinicalTrials.gov API v2 only | Never | Never |
| `vcf-join sync-refs` (HGNC / CIViC / ClinVar) | Public genomic reference tables only | Never | Never |
| `vcf-join build-index` (mutation extraction) | **Offline** | Never | Never |
| `vcf-join match` / `vcf-join-desktop` (VCF join → CSV) | **Strictly offline (zero network imports)** | Local read-only | Never |

- The `vcf_join.offline` package has **zero HTTP/network imports** (enforced by static AST tests and runtime socket-blocking tests in `tests/test_matcher.py`).
- The native desktop app (`vcf-join-desktop.exe`) and local browser UI (`vcf-join ui`) bind **strictly to `127.0.0.1`**, load zero external scripts/fonts/CDNs, and support `--offline-only` to disable the sync tab completely on air-gapped workstations.

---

## Quick Start

### Option A: Windows Desktop App (No Python Needed)

1. Download **`vcf-join-windows-x64.zip`** from the latest [`Build Windows Desktop & CLI Executables`](https://github.com/ilyaperepelitsa/vcf_join/actions/workflows/release-windows.yml) workflow run (contains `vcf-join-desktop.exe`, `vcf-join.exe`, and `QUICKSTART_WINDOWS.txt`).
2. Double-click **`vcf-join-desktop.exe`** — opens a native Windows desktop window (Microsoft Edge WebView2, zero terminal popups) with:
   - Native Windows **Browse...** folder pickers and **Save As...** CSV dialogs,
   - **Offline VCF Join** tab (local DuckDB join + **Open CSV Folder** in Explorer),
   - **Public Data Sync & Index** tab (one-click ClinicalTrials.gov sync with **Stop & Save Checkpoint** + HGNC/CIViC/ClinVar downloads),
   - Portable `./data` auto-detection (copy a synced `data/` folder right next to `vcf-join-desktop.exe` for air-gapped lab PCs; run `vcf-join-desktop.exe --offline-only` to lock out the sync tab).

### Option B: Python Install (Linux / macOS / Windows, Python 3.11+)

```bash
git clone https://github.com/ilyaperepelitsa/vcf_join.git
cd vcf_join

# With native desktop window support:
pip install -e ".[desktop]"

# Or CLI + local browser UI only:
pip install -e .
```

### Try the 5-Second Offline Demo (Zero Internet Required)

```bash
python examples/run_demo.py
```

Example output (using bundled zero-PHI fixtures in [`examples/`](examples/)):

```text
Indexed 5 trials -> 9 criteria across 4 trials.

Offline join finished: 2 VCFs, 6 carrier variants (1 enriched offline) -> 5 matches -> .../demo_matches.csv

SAMPLE             GENE    VARIANT   LEVEL          POLARITY   TRIAL        STATUS             CRITERION
--------------------------------------------------------------------------------------------------------
DEMO_LUNG_02       EGFR    L858R     exact_variant  inclusion  NCT90000002  RECRUITING         EGFR L858R
DEMO_MELANOMA_01   BRAF    V600E     exact_variant  inclusion  NCT90000001  RECRUITING         BRAF V600E
DEMO_RAW_03        BRAF    V600E     exact_variant  inclusion  NCT90000001  RECRUITING         BRAF V600E
DEMO_RAW_03        PIK3CA  H1047R    exact_variant  inclusion  NCT90000003  RECRUITING         PIK3CA H1047R
DEMO_RAW_03        BRCA2   S1982*    gene_level     inclusion  NCT90000004  NOT_YET_RECRUITING BRCA2 (mutation)
```

Notice what the demo automatically validates:
- `NORMAL_CTRL` (`GT=0/0`) is skipped; only variant carriers are emitted.
- `DEMO_RAW_03` has a **raw unannotated GRCh38 coordinate** (`chr7:140753336 A>T`) and is enriched **100% offline** via local ClinVar + CIViC Parquet to `BRAF V600E`.
- `KRAS G12C` is excluded from `NCT90000001` (`Exclusion Criteria`) and `NCT90000002` (`KRAS wild-type`).
- `NCT90000005` (`eGFR >= 60`, `MET all inclusion criteria`, `BID`, `ALL`) produces **zero** false positives.

---

## End-to-End Usage Examples

### 1. Sync Public Clinical Trials & Reference Tables (Connected Machine)

```bash
# Step 1: Download official HGNC genes (~17 MB) + CIViC CC0 cancer variants (~0.6 MB)
vcf-join sync-refs --data-dir ./data

# Optional: also download NCBI ClinVar (~200 MB/build) if your lab's VCFs are unannotated coordinates
vcf-join sync-refs --data-dir ./data --clinvar grch38   # or grch37 / both

# Step 2a: Fast recent slice (e.g., trials updated since Jan 2026) + auto-build index
vcf-join sync --data-dir ./data --since 2026-01-01 --rate 0.5 --auto-index

# Step 2b: Full ClinicalTrials.gov history (~617k studies, ~617 pages, ~15-20 min at 0.5 req/s)
# Safe to interrupt anytime (Ctrl+C) — checkpoints are saved after every page!
vcf-join sync --data-dir ./data --rate 0.5 --auto-index
```

**Resuming or fetching only new updates later:**

```bash
# Automatically resumes an interrupted scrape, or incrementally fetches only trials updated
# since the last completed watermark (with a 2-day overlap window and idempotent deduplication)
vcf-join sync --data-dir ./data --auto-index

# Inspect local Parquet database status, watermarks, references, and tracked VCF count
vcf-join status --data-dir ./data
```

### 2. Run Offline VCF Join → CSV (Strictly Local / Air-Gapped)

```bash
# Match an entire directory of .vcf / .vcf.gz files (RECRUITING trials only)
vcf-join match \
  --data-dir ./data \
  --vcf-dir /path/to/vcfs \
  --status RECRUITING,NOT_YET_RECRUITING \
  --out ./matches.csv

# Incremental mode: when a few new VCF files appear later, process ONLY the new/modified files
vcf-join match \
  --data-dir ./data \
  --vcf-dir /path/to/vcfs \
  --incremental \
  --out ./new_matches.csv

# Match specific VCF file(s), restrict to exact variant + codon/exon, and also write Parquet
vcf-join match \
  --data-dir ./data \
  --vcf ./patient_01.vcf.gz \
  --vcf ./patient_02.vcf.gz \
  --match-levels exact_variant,rsid,codon_exon \
  --out ./focused_matches.csv \
  --out-parquet ./focused_matches.parquet

# Also include trials where the mutation is explicitly excluded / wild-type (tagged criteria_polarity=exclusion)
vcf-join match \
  --data-dir ./data \
  --vcf-dir /path/to/vcfs \
  --include-exclusions \
  --out ./matches_with_exclusions.csv
```

### 3. Air-Gapped Institutional Windows Workflow

1. **Connected machine:** run `vcf-join-desktop.exe` (Sync tab) or `vcf-join.exe sync-refs` + `vcf-join.exe sync --auto-index` into `.\data\`.
2. **Transfer:** copy `vcf-join-desktop.exe` + `.\data\` (contains only public ClinicalTrials.gov & HGNC/CIViC/ClinVar Parquet files) to the air-gapped lab workstation.
3. **Air-gapped workstation:** launch `vcf-join-desktop.exe --offline-only` (auto-detects `.\data\` in the same folder and disables the sync tab completely).

### 4. Testing with Real Open-Access Academic VCFs

See [`examples/README.md`](examples/README.md) for commands to test against public PCGR TCGA somatic cancer VCFs (`T001-BRCA.grch37.vcf.gz`, `T001-COAD.grch37.vcf.gz`), SEQC2, and GIAB benchmark datasets.

---

## Output CSV Schema

Every row in the output CSV is one auditable `(sample, variant, trial)` match ordered from highest specificity (`exact_variant` → `rsid` → `codon_exon` → `gene_level`) and `inclusion` before `mentioned`/`exclusion`:

| Column | Example | Description |
|---|---|---|
| `sample_id` | `DEMO_MELANOMA_01` | VCF sample column name (or filename stem for site-only VCFs) |
| `vcf_file` | `sample_vep_grch38.vcf` | Source VCF basename (full local path is not leaked into CSV) |
| `genome_build` | `GRCh38` | Detected or specified assembly (`GRCh38` / `GRCh37`) |
| `chrom`, `pos`, `ref`, `alt` | `7`, `140753336`, `A`, `T` | Normalized genomic coordinate and allele |
| `genotype` | `0/1` | Sample genotype carrying the ALT allele (`0/0` and `./.` excluded) |
| `rsid` | `rs113488022` | dbSNP rsID (from VCF or offline ClinVar/CIViC enrichment) |
| `gene` | `BRAF` | HGNC canonical gene symbol (`HER2` → `ERBB2`, `C-KIT` → `KIT`) |
| `hgvs_p`, `hgvs_c`, `exon` | `V600E`, `c.1799T>A`, `EXON15` | Normalized protein/cDNA/exon annotation |
| `consequence`, `clnsig` | `missense_variant`, `pathogenic` | Functional consequence and clinical significance (when available) |
| `match_level` | `exact_variant` | `exact_variant`, `rsid`, `codon_exon`, or `gene_level` |
| `matched_criterion` | `BRAF V600E` | Normalized criterion extracted from the trial |
| `criteria_polarity` | `inclusion` | `inclusion`, `mentioned` (title/summary/keywords), or `exclusion` |
| `criteria_source` | `eligibility_inclusion` | Section where the criterion was found |
| `registry`, `trial_id` | `ctgov`, `NCT90000001` | Source clinical trial registry and trial identifier |
| `trial_status`, `trial_phase` | `RECRUITING`, `PHASE2` | Current study status and clinical phase(s) |
| `conditions`, `interventions` | `Melanoma\|Solid Tumors`, `DRUG:Encorafenib` | Pipe-delimited trial conditions and interventions |
| `countries` | `Germany\|United States` | Recruiting/study countries |
| `trial_title`, `trial_url` | `https://clinicaltrials.gov/study/NCT90000001` | Title and direct link |
| `last_update_post_date` | `2026-12-15` | Last update date on registry |
| `matched_snippet` | `...harboring a BRAF V600E/K mutation.` | Verbatim trial text snippet for instant human audit |

---

## Extensible Multi-Registry Architecture

All trials share a unified Parquet schema keyed by `(registry, trial_id)` via `TrialRegistryAdapter` ([`src/vcf_join/registries/base.py`](src/vcf_join/registries/base.py)):

- `ctgov` — **Implemented** (ClinicalTrials.gov API v2)
- `eu_ctis` — Planned (EU Clinical Trials Information System, `euclinicaltrials.eu/ctis-public-api`)
- `nci_cts` — Planned (NCI Clinical Trials Search API v2)
- `who_ictrp` — Planned (WHO International Clinical Trials Registry Platform)

Run `vcf-join registries` to inspect registered adapters.

---

## Development, Testing & Windows Packaging

```bash
# Set up virtual environment with dev + desktop extras
uv venv .venv
uv pip install --python .venv/bin/python -e ".[dev]"

# Run the full test suite (all tests run 100% offline, including AST + socket-blocking privacy guards)
.venv/bin/pytest -v

# Run with coverage report
.venv/bin/pytest -v --cov=vcf_join --cov-report=term-missing

# Run the bundled zero-internet demo
.venv/bin/python examples/run_demo.py
```

**Local Windows `.exe` build (on Windows 10/11):**

```powershell
.\packaging\build_windows.ps1
# Produces dist\vcf-join-desktop.exe and dist\vcf-join.exe
```

**Test suite overview (`tests/`):**
- `tests/test_ctgov_sync.py` — cursor pagination, `429 Retry-After` backoff, crash-resume checkpoints, cooperative cancellation, incremental upsert deduplication, registry router.
- `tests/test_references.py` — HGNC approved gene + alias resolver, CIViC nightly TSV parser, ClinVar `.vcf.gz` → Parquet streaming parser.
- `tests/test_extractor.py` — exact protein/cDNA/rsID, codon/exon shorthand (`ex19del`, `ex20ins`), multi-AA (`V600E/K`, `G12C/D/V`), slash genes (`BRCA1/2`, `NTRK1/2/3`), inclusion/exclusion polarity & negation (`wild-type`, `testing is not required`), clinical false-positive rejection (`eGFR`, `MET criteria`, `BID`, `ALL`, `Phase II`).
- `tests/test_vcf_parser.py` — VEP `CSQ`, SnpEff `ANN`, ANNOVAR, `.vcf.gz`, multi-sample `GT` carrier filtering, multi-allelic phased sites, site-only VCFs, GRCh38/GRCh37 contig build auto-detection.
- `tests/test_matcher.py` — offline DuckDB join across all match tiers, offline ClinVar + CIViC coordinate enrichment, incremental VCF manifest, static AST zero-network-import audit, runtime `socket.socket` kill test.
- `tests/test_cli.py` — end-to-end Click CLI tests (`registries`, `status`, `build-index`, `match`, `--incremental`, `--out-parquet`).
- `tests/test_ui.py` — loopback-only enforcement, status/match/download/manifest-reset APIs, `--offline-only` 403 sync lock, native dialog hooks, `desktop --check-file`.
- `tests/test_examples_e2e.py` — runs `examples/run_demo.py` under a strict socket-blocking guard and asserts all expected matches and negative guards.
