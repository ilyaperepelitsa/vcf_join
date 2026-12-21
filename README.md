# vcf_join

**Privacy-first, offline VCF-to-clinical-trials SQL join pipeline** backed by local **Parquet** files and **DuckDB** — zero LLMs, zero cloud transfer of patient genomic files.

Built for medical research environments where patient `.vcf` / `.vcf.gz` files must stay strictly local on institutional workstations (including air-gapped Windows machines).

---

## Privacy & Security Guarantee

`vcf_join` enforces a hard architectural boundary between **online public-data sync** and **offline patient-VCF matching**:

| Stage | Network access | Touches patient VCFs? | Uses LLMs? |
|---|---|---|---|
| `vcf-join sync` (public clinical trials) | ClinicalTrials.gov API v2 only | Never | Never |
| `vcf-join sync-refs` (HGNC / CIViC / ClinVar) | Public genomic reference tables only | Never | Never |
| `vcf-join build-index` (mutation extraction) | **Offline** | Never | Never |
| `vcf-join match` / `vcf-join ui` (VCF join -> CSV) | **Strictly offline (zero network imports)** | Local read-only | Never |

- The `vcf_join.offline` package has **zero HTTP/network imports** (enforced by static AST tests and runtime socket-blocking tests).
- The local browser UI (`vcf-join ui`) binds **strictly to `127.0.0.1`**, loads zero external scripts/fonts/CDNs, and writes output CSVs directly to disk.
- You can run `sync` + `sync-refs` + `build-index` on a connected machine, copy the `./data/` Parquet folder to an air-gapped Windows machine, and run `match` / `ui` completely offline.

---

## Quick Start

### Option A: Windows Desktop App (No Python Needed)

1. Download **`vcf-join-windows-x64.zip`** from the latest `Build Windows Desktop & CLI Executables` run on GitHub Actions (contains `vcf-join-desktop.exe`, `vcf-join.exe`, and `QUICKSTART_WINDOWS.txt`).
2. Double-click **`vcf-join-desktop.exe`** — opens a native Windows desktop window (Edge WebView2, zero terminal popups) with:
   - Native Windows **Browse...** folder picker and **Save As...** CSV dialogs,
   - **Offline VCF Join** tab (strictly local DuckDB join + **Open CSV Folder** button),
   - **Public Data Sync & Index** tab (one-click ClinicalTrials.gov sync with **Stop & Save Checkpoint** + HGNC/CIViC/ClinVar downloads),
   - Portable `./data` auto-detection (copy a synced `data/` folder next to `vcf-join-desktop.exe` for air-gapped machines; pass `--offline-only` to disable the sync tab completely).

### Option B: Python Install (Linux / macOS / Windows with Python 3.11+)

```bash
pip install -e ".[desktop]"   # includes native desktop window (`vcf-join-desktop` / `vcf-join desktop`)
# or CLI + local browser UI only:
pip install -e .
```

### 1. Sync public clinical trials & reference tables (connected machine)

```bash
# Sync official HGNC gene symbols + CIViC CC0 cancer variants (~18 MB total)
vcf-join sync-refs --data-dir ./data

# Optional: also sync NCBI ClinVar (~200 MB/build) if your VCFs are UNANNOTATED coordinates
vcf-join sync-refs --data-dir ./data --clinvar grch38   # or grch37 / both

# Sync ClinicalTrials.gov API v2 politely (resumable, checkpointed after every page)
# Tip: use --since 2025-01-01 for a fast slice, or omit --since for full history (~617 pages, ~15-20 min at 0.5 req/s)
vcf-join sync --data-dir ./data --rate 0.5 --auto-index
```

To fetch only new/updated trials later:

```bash
# Automatically resumes an interrupted scrape, or incrementally fetches updates since the last watermark (-2d overlap)
vcf-join sync --data-dir ./data --auto-index
```

### 2. Run offline VCF join -> CSV (strictly local, no network)

```bash
# Match all .vcf / .vcf.gz files in a directory
vcf-join match \
  --data-dir ./data \
  --vcf-dir /path/to/vcfs \
  --status RECRUITING,NOT_YET_RECRUITING \
  --out ./matches.csv

# Incremental mode: when a few new VCF files appear in the directory, process ONLY the new/modified files
vcf-join match \
  --data-dir ./data \
  --vcf-dir /path/to/vcfs \
  --incremental \
  --out ./new_matches.csv
```

### 3. Or launch the local offline browser interface

```bash
vcf-join ui --data-dir ./data
```

Opens `http://127.0.0.1:8765/` with a simple form to point at your VCF directory, choose incremental mode and filters, inspect matches with verbatim trial snippets, and download the CSV.

---

## How VCF-to-Trial Matching Works (Without LLMs)

ClinicalTrials.gov stores mutation requirements in free-text eligibility criteria (`BRAF V600E`, `EGFR exon 19 deletion`, `BRCA1/2 mutation`, `KRAS wild-type`), whereas VCF files store genomic coordinates and optional pipeline annotations.

1. **Multi-format offline VCF reader (`vcf_join/offline/vcf_parser.py`):**
   - Pure Python (`.vcf` and `.vcf.gz`), zero native C/HTSlib dependencies (runs cleanly on Windows).
   - Supports **Ensembl VEP (`CSQ`)**, **SnpEff (`ANN`)**, **ANNOVAR (`Gene.refGene` / `AAChange.refGene`)**, dbSNP `rsID`s, multi-sample genotype (`GT`) filtering (skips `0/0` / `./.` carriers), multi-allelic ALT splitting, and auto-detects **GRCh38 vs GRCh37** from VCF headers/contig lengths.
   - **Unannotated VCF fallback:** If variants lack gene/protein annotations, DuckDB enriches them locally against synced **NCBI ClinVar** + **CIViC** Parquet tables (`(chrom, pos, ref, alt)` -> `gene`, `rsid`, `clinvar_id`, `hgvs_p`, `clnsig`).
2. **Deterministic trial mutation extractor (`vcf_join/extraction/extractor.py`):**
   - Splits `eligibilityCriteria` into **Inclusion** vs. **Exclusion** sections and tags clause-level negation (`wild-type`, `negative for`, `without`, `no ... mutation`) so excluded mutations are never misreported as inclusions.
   - Validates genes against the **HGNC** whitelist/alias table (`HER2 -> ERBB2`, `C-KIT -> KIT`, `BRCA1/2 -> BRCA1 + BRCA2`) and filters clinical/English false positives (`MET criteria`, `eGFR >= 60`, `ALL patients`, `BID`, `Phase II`).
   - Extracts 4 auditable match tiers: `exact_variant`, `rsid`, `codon_exon`, and `gene_level`, storing the verbatim `matched_snippet` alongside each row.
3. **Embedded SQL Join (`DuckDB`):**
   - Joins normalized VCF variant keys against `data/index/trial_criteria.parquet` and `data/trials/*.parquet` and writes a flat Excel-ready CSV.

---

## Windows Standalone `.exe` Packaging

- **GitHub Actions:** Trigger the `Build Windows Executable` workflow (or push a `v*` tag) to produce a standalone `vcf-join.exe` via PyInstaller.
- **Local Windows build:** Run `.\packaging\build_windows.ps1` on Windows 10/11.

---

## Extensible Multi-Registry Architecture

All trial records use a unified Parquet schema keyed by `(registry, trial_id)` via `TrialRegistryAdapter` (`src/vcf_join/registries/base.py`):

- `ctgov` — **Implemented** (ClinicalTrials.gov API v2)
- `eu_ctis` — Planned (EU Clinical Trials Information System, `euclinicaltrials.eu/ctis-public-api`)
- `nci_cts` — Planned (NCI Clinical Trials Search API v2)
- `who_ictrp` — Planned (WHO International Clinical Trials Registry Platform)

Run `vcf-join registries` to inspect registered adapters.

---

## Development & Testing

```bash
uv venv .venv
uv pip install --python .venv/bin/python -e ".[dev]"
.venv/bin/pytest -v
```
