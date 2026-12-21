"""Command-line interface for vcf-join."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import click
import pyarrow.parquet as pq

from vcf_join import PARSER_VERSION, __version__
from vcf_join.config import DataPaths
from vcf_join.extraction.extractor import build_trial_criteria_index
from vcf_join.offline.manifest import VcfManifest
from vcf_join.offline.matcher import MatchOptions, run_offline_match
from vcf_join.references.civic import sync_civic
from vcf_join.references.clinvar import sync_clinvar
from vcf_join.references.hgnc import sync_hgnc
from vcf_join.registries.registry import get_adapter, list_registries


def collect_status(paths: DataPaths) -> dict[str, Any]:
    """Gather local database, reference, index, and VCF manifest status (100% offline)."""
    registries_info: dict[str, Any] = {}
    if paths.trials_dir.exists():
        for pq_file in sorted(paths.trials_dir.glob("*.parquet")):
            reg = pq_file.stem
            num_rows = pq.read_metadata(pq_file).num_rows
            state_file = paths.registry_state_file(reg)
            state = (
                json.loads(state_file.read_text(encoding="utf-8"))
                if state_file.exists()
                else {}
            )
            registries_info[reg] = {
                "studies": num_rows,
                "size_mb": round(pq_file.stat().st_size / (1024 * 1024), 2),
                "watermark_date": state.get("last_completed_watermark"),
                "last_completed_at": state.get("last_completed_at"),
                "has_resume_checkpoint": bool((state.get("in_progress") or {}).get("next_page_token")),
                "partial_max_date": state.get("last_partial_max_date"),
            }

    refs_info = {
        "hgnc": {
            "present": paths.hgnc_parquet.exists(),
            "rows": pq.read_metadata(paths.hgnc_parquet).num_rows if paths.hgnc_parquet.exists() else 0,
        },
        "civic": {
            "present": paths.civic_parquet.exists(),
            "rows": pq.read_metadata(paths.civic_parquet).num_rows if paths.civic_parquet.exists() else 0,
        },
        "clinvar_grch38": {
            "present": paths.clinvar_parquet("grch38").exists(),
            "rows": (
                pq.read_metadata(paths.clinvar_parquet("grch38")).num_rows
                if paths.clinvar_parquet("grch38").exists()
                else 0
            ),
        },
        "clinvar_grch37": {
            "present": paths.clinvar_parquet("grch37").exists(),
            "rows": (
                pq.read_metadata(paths.clinvar_parquet("grch37")).num_rows
                if paths.clinvar_parquet("grch37").exists()
                else 0
            ),
        },
    }

    index_meta = (
        json.loads(paths.index_meta_file.read_text(encoding="utf-8"))
        if paths.index_meta_file.exists()
        else None
    )

    manifest = VcfManifest(paths.vcf_manifest_file)
    return {
        "version": __version__,
        "parser_version": PARSER_VERSION,
        "data_dir": str(paths.root),
        "registries": registries_info,
        "references": refs_info,
        "index": index_meta,
        "tracked_vcf_files": len(manifest.entries),
    }


@click.group()
@click.version_option(version=__version__, prog_name="vcf-join")
def main() -> None:
    """Privacy-first offline VCF-to-clinical-trials SQL join tool."""


@main.command("registries")
def cmd_registries() -> None:
    """List supported and planned clinical trial registries."""
    for reg in list_registries():
        click.echo(f"{reg['name']:<12} [{reg['status']:<11}] {reg['description']}")


@main.command("sync")
@click.option("--data-dir", type=click.Path(path_type=Path), default=Path("./data"), show_default=True)
@click.option("--registry", default="ctgov", show_default=True, help="Registry adapter name (default: ctgov).")
@click.option("--since", default=None, help="Fetch studies updated on/after YYYY-MM-DD (overrides watermark).")
@click.option("--full", is_flag=True, help="Force a full-history sync from scratch.")
@click.option("--no-resume", is_flag=True, help="Do not resume an interrupted checkpoint.")
@click.option("--max-pages", type=int, default=None, help="Stop after N pages (checkpoint is saved for resume).")
@click.option("--page-size", type=int, default=1000, show_default=True, help="Studies per API request (1..1000).")
@click.option("--rate", type=float, default=0.5, show_default=True, help="Polite rate limit in requests/second.")
@click.option("--overlap-days", type=int, default=2, show_default=True, help="Watermark safety overlap in days.")
@click.option("--auto-index/--no-auto-index", default=False, show_default=True, help="Rebuild mutation index after sync.")
def cmd_sync(
    data_dir: Path,
    registry: str,
    since: str | None,
    full: bool,
    no_resume: bool,
    max_pages: int | None,
    page_size: int,
    rate: float,
    overlap_days: int,
    auto_index: bool,
) -> None:
    """Sync public clinical trials into local Parquet (resumable & incremental)."""
    paths = DataPaths.from_dir(data_dir)
    adapter = get_adapter(registry, paths)

    def _progress(pages: int, studies: int, max_dt: str | None) -> None:
        click.echo(f"  page {pages:>4d} | fetched {studies:>7d} studies | latest date: {max_dt or '-'}")

    click.echo(f"Syncing '{registry}' into {paths.root} (rate={rate} req/s, page_size={page_size})...")
    result = adapter.sync(
        since=since,
        full=full,
        resume=not no_resume,
        max_pages=max_pages,
        page_size=page_size,
        rate_limit_rps=rate,
        overlap_days=overlap_days,
        on_progress=_progress,
    )
    click.echo(
        f"Done ({result.mode}): fetched {result.studies_fetched} studies across {result.pages_fetched} pages. "
        f"Total in DB: {result.total_studies_in_db}. Completed={result.completed}. "
        f"Watermark={result.watermark_date or 'partial (resumable)'}."
    )
    if auto_index:
        meta = build_trial_criteria_index(paths)
        click.echo(
            f"Rebuilt index: {meta['total_criteria_rows']} criteria rows across "
            f"{meta['trials_with_genomic_criteria']} / {meta['total_trials_scanned']} trials."
        )


@main.command("sync-refs")
@click.option("--data-dir", type=click.Path(path_type=Path), default=Path("./data"), show_default=True)
@click.option("--hgnc/--no-hgnc", default=True, show_default=True, help="Sync HGNC official gene symbols (~17 MB).")
@click.option("--civic/--no-civic", default=True, show_default=True, help="Sync CIViC CC0 cancer variants (~0.6 MB).")
@click.option(
    "--clinvar",
    type=click.Choice(["none", "grch38", "grch37", "both"], case_sensitive=False),
    default="none",
    show_default=True,
    help="Optionally sync NCBI ClinVar VCF (~200 MB/build) for offline unannotated-VCF coordinate lookup.",
)
def cmd_sync_refs(data_dir: Path, hgnc: bool, civic: bool, clinvar: str) -> None:
    """Download public genomic reference tables (HGNC, CIViC, optional ClinVar) into local Parquet."""
    paths = DataPaths.from_dir(data_dir)
    if hgnc:
        click.echo("Downloading HGNC complete gene set...")
        n = sync_hgnc(paths)
        click.echo(f"  HGNC saved: {n} approved human genes -> {paths.hgnc_parquet}")
    if civic:
        click.echo("Downloading CIViC nightly variants (CC0)...")
        n = sync_civic(paths)
        click.echo(f"  CIViC saved: {n} variant rows -> {paths.civic_parquet}")
    cv = clinvar.lower()
    builds = ["grch38", "grch37"] if cv == "both" else ([] if cv == "none" else [cv])
    for b in builds:
        click.echo(f"Downloading NCBI ClinVar ({b.upper()}) and converting to Parquet...")
        n = sync_clinvar(
            paths,
            build=b,
            on_download_mb=lambda done, tot: click.echo(
                f"  downloaded {done:.0f} / {tot:.0f} MB..." if tot > 0 else f"  downloaded {done:.0f} MB..."
            ),
        )
        click.echo(f"  ClinVar {b.upper()} saved: {n} variant rows -> {paths.clinvar_parquet(b)}")


@main.command("build-index")
@click.option("--data-dir", type=click.Path(path_type=Path), default=Path("./data"), show_default=True)
def cmd_build_index(data_dir: Path) -> None:
    """Extract normalized gene/mutation criteria from synced Parquet trials (offline, zero LLMs)."""
    paths = DataPaths.from_dir(data_dir)
    click.echo(f"Building deterministic trial criteria index (parser v{PARSER_VERSION})...")
    meta = build_trial_criteria_index(paths)
    click.echo(
        f"Indexed {meta['total_trials_scanned']} trials -> "
        f"{meta['trials_with_genomic_criteria']} trials with genomic criteria "
        f"({meta['total_criteria_rows']} criteria rows) -> {paths.trial_criteria_parquet}"
    )


@main.command("match")
@click.option("--data-dir", type=click.Path(path_type=Path), default=Path("./data"), show_default=True)
@click.option("--vcf-dir", type=click.Path(path_type=Path), default=None, help="Directory containing .vcf / .vcf.gz files.")
@click.option("--vcf", "vcf_files", type=click.Path(path_type=Path), multiple=True, help="Explicit VCF file(s) (repeatable).")
@click.option("--out", "out_csv", type=click.Path(path_type=Path), default=Path("./vcf_join_matches.csv"), show_default=True)
@click.option("--out-parquet", type=click.Path(path_type=Path), default=None, help="Optional Parquet output path.")
@click.option("--incremental", is_flag=True, help="Only process new/modified VCF files not yet in the local manifest.")
@click.option("--rematch-on-index-change", is_flag=True, help="With --incremental, re-process VCFs if trial index changed.")
@click.option("--no-update-manifest", is_flag=True, help="Do not record processed VCF files in the manifest.")
@click.option("--no-recursive", is_flag=True, help="Do not scan subdirectories of --vcf-dir.")
@click.option("--pass-only/--all-filters", default=True, show_default=True, help="Keep only FILTER=PASS (or '.') variants.")
@click.option(
    "--genome-build",
    type=click.Choice(["auto", "grch38", "grch37"], case_sensitive=False),
    default="auto",
    show_default=True,
)
@click.option(
    "--status",
    default="",
    help="Comma-separated trial statuses to keep (e.g. RECRUITING,NOT_YET_RECRUITING). Empty = all.",
)
@click.option(
    "--match-levels",
    default="exact_variant,rsid,codon_exon,gene_level",
    show_default=True,
    help="Comma-separated match levels: exact_variant,rsid,codon_exon,gene_level.",
)
@click.option("--include-exclusions", is_flag=True, help="Also output trials where the variant appears in exclusion/wild-type criteria.")
@click.option("--no-mentioned", is_flag=True, help="Only keep explicit eligibility inclusion criteria (exclude title/summary mentions).")
def cmd_match(
    data_dir: Path,
    vcf_dir: Path | None,
    vcf_files: tuple[Path, ...],
    out_csv: Path,
    out_parquet: Path | None,
    incremental: bool,
    rematch_on_index_change: bool,
    no_update_manifest: bool,
    no_recursive: bool,
    pass_only: bool,
    genome_build: str,
    status: str,
    match_levels: str,
    include_exclusions: bool,
    no_mentioned: bool,
) -> None:
    """Offline SQL join of local VCF files against synced Parquet clinical trials -> CSV."""
    if vcf_dir is None and not vcf_files:
        raise click.UsageError("Provide --vcf-dir and/or at least one --vcf file.")

    paths = DataPaths.from_dir(data_dir)
    options = MatchOptions(
        vcf_dir=vcf_dir,
        vcf_paths=list(vcf_files),
        recursive=not no_recursive,
        out_csv=out_csv,
        out_parquet=out_parquet,
        incremental=incremental,
        rematch_on_index_change=rematch_on_index_change,
        update_manifest=not no_update_manifest,
        pass_only=pass_only,
        genome_build=genome_build,
        statuses=[s.strip() for s in status.split(",") if s.strip()],
        match_levels=[m.strip() for m in match_levels.split(",") if m.strip()],
        include_exclusions=include_exclusions,
        include_mentioned=not no_mentioned,
    )

    summary = run_offline_match(paths, options)
    click.echo(
        f"Offline join complete:\n"
        f"  VCF files discovered : {summary.files_discovered}\n"
        f"  VCF files processed  : {summary.files_processed} (skipped incremental: {summary.files_skipped_incremental})\n"
        f"  Variants loaded      : {summary.variants_loaded} (enriched offline: {summary.variants_enriched_offline})\n"
        f"  Matches written      : {summary.matches_written} ({summary.unique_samples_matched} samples x {summary.unique_trials_matched} trials)\n"
        f"  CSV output           : {summary.out_csv}"
    )
    if summary.out_parquet:
        click.echo(f"  Parquet output       : {summary.out_parquet}")


@main.command("status")
@click.option("--data-dir", type=click.Path(path_type=Path), default=Path("./data"), show_default=True)
@click.option("--json", "as_json", is_flag=True, help="Output status as JSON.")
def cmd_status(data_dir: Path, as_json: bool) -> None:
    """Show local Parquet trial DB, reference tables, index, and VCF manifest status."""
    paths = DataPaths.from_dir(data_dir)
    info = collect_status(paths)
    if as_json:
        click.echo(json.dumps(info, indent=2))
        return

    click.echo(f"vcf-join v{info['version']} (parser v{info['parser_version']})")
    click.echo(f"Data directory: {info['data_dir']}")
    click.echo("\nSynced registries:")
    if not info["registries"]:
        click.echo("  (none - run `vcf-join sync`)")
    for reg, rinfo in info["registries"].items():
        click.echo(
            f"  {reg}: {rinfo['studies']:,} studies ({rinfo['size_mb']} MB) | "
            f"watermark={rinfo['watermark_date'] or 'partial'} | "
            f"resumable={rinfo['has_resume_checkpoint']}"
        )

    click.echo("\nOffline references:")
    for name, ref in info["references"].items():
        mark = f"{ref['rows']:,} rows" if ref["present"] else "not synced"
        click.echo(f"  {name:<16}: {mark}")

    click.echo("\nTrial criteria index:")
    idx = info["index"]
    if idx:
        click.echo(
            f"  {idx['total_criteria_rows']:,} criteria across "
            f"{idx['trials_with_genomic_criteria']:,} / {idx['total_trials_scanned']:,} trials "
            f"(built {idx['built_at']})"
        )
    else:
        click.echo("  (not built - run `vcf-join build-index`)")

    click.echo(f"\nTracked VCF files in incremental manifest: {info['tracked_vcf_files']}")


@main.command("ui")
@click.option("--data-dir", type=click.Path(path_type=Path), default=Path("./data"), show_default=True)
@click.option("--host", default="127.0.0.1", show_default=True, help="Loopback bind host.")
@click.option("--port", type=int, default=8765, show_default=True, help="Local TCP port.")
@click.option("--no-open", is_flag=True, help="Do not auto-open the system browser.")
@click.option("--offline-only", is_flag=True, help="Hide/disable the Public Data Sync tab (for air-gapped machines).")
def cmd_ui(data_dir: Path, host: str, port: int, no_open: bool, offline_only: bool) -> None:
    """Launch the local offline browser interface on 127.0.0.1."""
    from vcf_join.ui.server import run_ui_server

    paths = DataPaths.from_dir(data_dir)
    run_ui_server(paths, host=host, port=port, open_browser=not no_open, offline_only=offline_only)


@main.command("desktop")
@click.option("--data-dir", type=click.Path(path_type=Path), default=None, help="Local Parquet data directory.")
@click.option("--offline-only", is_flag=True, help="Hide/disable the Public Data Sync tab (for air-gapped machines).")
@click.option("--browser", is_flag=True, help="Open in default browser instead of native desktop window.")
def cmd_desktop(data_dir: Path | None, offline_only: bool, browser: bool) -> None:
    """Launch the native Desktop window (Windows WebView2 / macOS / Linux)."""
    from vcf_join.desktop import launch_desktop

    launch_desktop(data_dir=data_dir, offline_only=offline_only, browser_fallback=browser)
