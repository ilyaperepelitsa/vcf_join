"""Strictly loopback (127.0.0.1) HTTP server serving the offline & desktop vcf-join UI.

Zero external assets, zero cloud calls during matching, zero telemetry.
Patient VCF files are read strictly locally by `vcf_join.offline`.
"""

from __future__ import annotations

import csv
import json
import os
import subprocess
import sys
import threading
import webbrowser
from datetime import datetime, timezone
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any, Callable
from urllib.parse import parse_qs, urlparse

from vcf_join.cli import collect_status
from vcf_join.config import DataPaths
from vcf_join.extraction.extractor import build_trial_criteria_index
from vcf_join.offline.matcher import MatchOptions, run_offline_match
from vcf_join.references.civic import sync_civic
from vcf_join.references.clinvar import sync_clinvar
from vcf_join.references.hgnc import sync_hgnc
from vcf_join.registries.registry import get_adapter

LOOPBACK_HOSTS = frozenset({"127.0.0.1", "localhost", "::1"})

FolderPicker = Callable[[str], str | None]
SaveCsvPicker = Callable[[str, str], str | None]


def _static_index_path() -> Path:
    if getattr(sys, "frozen", False) and hasattr(sys, "_MEIPASS"):
        base = Path(sys._MEIPASS) / "vcf_join" / "ui" / "static"
    else:
        base = Path(__file__).resolve().parent / "static"
    return base / "index.html"


def _read_csv_preview(csv_path: Path, limit: int = 200) -> list[dict[str, str]]:
    if not csv_path.exists():
        return []
    rows: list[dict[str, str]] = []
    with open(csv_path, "r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        for i, row in enumerate(reader):
            if i >= limit:
                break
            rows.append(dict(row))
    return rows


def _reveal_in_file_manager(target_path: Path) -> bool:
    """Open the OS file manager (Windows Explorer / Finder / xdg-open) at the target file or folder."""
    resolved = target_path.expanduser().resolve()
    folder = resolved.parent if resolved.is_file() else resolved
    if not folder.exists():
        return False
    try:
        if sys.platform == "win32":
            if resolved.is_file():
                subprocess.Popen(["explorer", "/select,", str(resolved)])
            else:
                os.startfile(str(folder))  # type: ignore[attr-defined]
            return True
        if sys.platform == "darwin":
            if resolved.is_file():
                subprocess.Popen(["open", "-R", str(resolved)])
            else:
                subprocess.Popen(["open", str(folder)])
            return True
        subprocess.Popen(["xdg-open", str(folder)])
        return True
    except Exception:
        return False


class _SyncJobManager:
    """Thread-safe background job runner for public registry/reference sync & indexing."""

    def __init__(self) -> None:
        self._lock = threading.Lock()
        self._cancel = threading.Event()
        self._state: dict[str, Any] = {
            "running": False,
            "task": "",
            "logs": [],
            "pages_fetched": 0,
            "studies_fetched": 0,
            "latest_date": None,
            "error": None,
            "finished_at": None,
            "completed": None,
        }

    def snapshot(self) -> dict[str, Any]:
        with self._lock:
            return {
                **self._state,
                "logs": list(self._state["logs"]),
            }

    def _log(self, line: str) -> None:
        ts = datetime.now(timezone.utc).strftime("%H:%M:%S")
        with self._lock:
            self._state["logs"].append(f"[{ts}] {line}")
            if len(self._state["logs"]) > 200:
                self._state["logs"] = self._state["logs"][-200:]

    def request_cancel(self) -> bool:
        with self._lock:
            if not self._state["running"]:
                return False
            self._cancel.set()
        self._log("Stop requested — finishing current page and saving resumable checkpoint...")
        return True

    def start(self, task_name: str, fn: Callable[[Callable[[str], None], threading.Event, Callable[[int, int, str | None], None]], None]) -> bool:
        with self._lock:
            if self._state["running"]:
                return False
            self._cancel.clear()
            self._state = {
                "running": True,
                "task": task_name,
                "logs": [],
                "pages_fetched": 0,
                "studies_fetched": 0,
                "latest_date": None,
                "error": None,
                "finished_at": None,
                "completed": None,
            }

        def _update_progress(pages: int, studies: int, latest_dt: str | None) -> None:
            with self._lock:
                self._state["pages_fetched"] = pages
                self._state["studies_fetched"] = studies
                self._state["latest_date"] = latest_dt
            self._log(f"Page {pages}: fetched {studies:,} studies (latest date: {latest_dt or '-'})")

        def _runner() -> None:
            try:
                fn(self._log, self._cancel, _update_progress)
                with self._lock:
                    self._state["completed"] = not self._cancel.is_set()
            except Exception as exc:
                self._log(f"ERROR: {exc}")
                with self._lock:
                    self._state["error"] = str(exc)
                    self._state["completed"] = False
            finally:
                with self._lock:
                    self._state["running"] = False
                    self._state["finished_at"] = datetime.now(timezone.utc).isoformat()

        threading.Thread(target=_runner, daemon=True).start()
        return True


def create_server(
    paths: DataPaths,
    *,
    host: str = "127.0.0.1",
    port: int = 8765,
    offline_only: bool = False,
    desktop_mode: bool = False,
    folder_picker: FolderPicker | None = None,
    save_csv_picker: SaveCsvPicker | None = None,
    settings_loader: Callable[[], dict[str, Any]] | None = None,
    settings_saver: Callable[[dict[str, Any]], dict[str, Any]] | None = None,
) -> ThreadingHTTPServer:
    """Create a loopback-only ThreadingHTTPServer for the local UI."""
    if host not in LOOPBACK_HOSTS:
        raise ValueError(
            f"Refusing to bind local patient-VCF UI to non-loopback host '{host}'. "
            "Use 127.0.0.1 or localhost."
        )

    index_html = _static_index_path().read_text(encoding="utf-8")
    last_csv_holder: dict[str, Path | None] = {"path": None}
    active_data_dir_holder: dict[str, DataPaths] = {"paths": paths}
    sync_jobs = _SyncJobManager()

    class Handler(BaseHTTPRequestHandler):
        def log_message(self, format: str, *args: Any) -> None:  # noqa: A002
            return

        def _send_json(self, code: int, payload: dict[str, Any]) -> None:
            body = json.dumps(payload).encode("utf-8")
            self.send_response(code)
            self.send_header("Content-Type", "application/json; charset=utf-8")
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Cache-Control", "no-store")
            self.end_headers()
            self.wfile.write(body)

        def _read_json_body(self) -> dict[str, Any] | None:
            try:
                length = int(self.headers.get("Content-Length", "0"))
                raw = self.rfile.read(length) if length > 0 else b"{}"
                return json.loads(raw.decode("utf-8"))
            except Exception as exc:
                self._send_json(HTTPStatus.BAD_REQUEST, {"error": f"Invalid JSON: {exc}"})
                return None

        def _resolve_paths(self, req_dir: str | None) -> DataPaths:
            if req_dir and req_dir.strip():
                p = DataPaths.from_dir(req_dir.strip())
                active_data_dir_holder["paths"] = p
                return p
            return active_data_dir_holder["paths"]

        def do_GET(self) -> None:  # noqa: N802
            parsed = urlparse(self.path)
            if parsed.path in ("/", "/index.html"):
                body = index_html.encode("utf-8")
                self.send_response(HTTPStatus.OK)
                self.send_header("Content-Type", "text/html; charset=utf-8")
                self.send_header("Content-Length", str(len(body)))
                self.end_headers()
                self.wfile.write(body)
                return

            if parsed.path == "/api/status":
                qs = parse_qs(parsed.query)
                req_dir = qs.get("data_dir", [None])[0]
                active_paths = self._resolve_paths(req_dir)
                info = collect_status(active_paths)
                info["desktop_mode"] = desktop_mode
                info["offline_only"] = offline_only
                info["has_dialogs"] = folder_picker is not None
                info["saved_settings"] = settings_loader() if settings_loader else {}
                self._send_json(HTTPStatus.OK, info)
                return

            if parsed.path == "/api/sync/status":
                self._send_json(HTTPStatus.OK, sync_jobs.snapshot())
                return

            if parsed.path == "/api/download":
                csv_path = last_csv_holder["path"]
                if not csv_path or not csv_path.exists():
                    self._send_json(HTTPStatus.NOT_FOUND, {"error": "No CSV generated yet."})
                    return
                data = csv_path.read_bytes()
                self.send_response(HTTPStatus.OK)
                self.send_header("Content-Type", "text/csv; charset=utf-8")
                self.send_header("Content-Disposition", f'attachment; filename="{csv_path.name}"')
                self.send_header("Content-Length", str(len(data)))
                self.end_headers()
                self.wfile.write(data)
                return

            self._send_json(HTTPStatus.NOT_FOUND, {"error": "Not found"})

        def do_POST(self) -> None:  # noqa: N802
            parsed = urlparse(self.path)
            body = self._read_json_body()
            if body is None:
                return

            if parsed.path == "/api/dialog/folder":
                if folder_picker is None:
                    self._send_json(HTTPStatus.OK, {"supported": False, "path": None})
                    return
                initial = str(body.get("initial_dir") or "")
                chosen = folder_picker(initial)
                self._send_json(HTTPStatus.OK, {"supported": True, "path": chosen})
                return

            if parsed.path == "/api/dialog/save-csv":
                if save_csv_picker is None:
                    self._send_json(HTTPStatus.OK, {"supported": False, "path": None})
                    return
                initial = str(body.get("initial_dir") or "")
                default_name = str(body.get("default_name") or "vcf_join_matches.csv")
                chosen = save_csv_picker(initial, default_name)
                self._send_json(HTTPStatus.OK, {"supported": True, "path": chosen})
                return

            if parsed.path == "/api/open-folder":
                raw_path = str(body.get("path") or "").strip()
                target = Path(raw_path) if raw_path else (last_csv_holder["path"] or active_data_dir_holder["paths"].root)
                ok = _reveal_in_file_manager(target)
                self._send_json(HTTPStatus.OK, {"opened": ok, "path": str(target)})
                return

            if parsed.path == "/api/manifest/reset":
                active_paths = self._resolve_paths(body.get("data_dir"))
                mf = active_paths.vcf_manifest_file
                mf.unlink(missing_ok=True)
                self._send_json(HTTPStatus.OK, {"reset": True})
                return

            if parsed.path == "/api/match":
                vcf_dir_raw = str(body.get("vcf_dir") or "").strip()
                if not vcf_dir_raw:
                    self._send_json(HTTPStatus.BAD_REQUEST, {"error": "Please choose a VCF directory or file path."})
                    return

                active_paths = self._resolve_paths(body.get("data_dir"))
                out_csv_raw = str(body.get("out_csv") or "").strip() or str(
                    active_paths.root / "output" / "vcf_join_matches.csv"
                )
                statuses_raw = body.get("statuses") or []
                if isinstance(statuses_raw, str):
                    statuses = [s.strip() for s in statuses_raw.split(",") if s.strip()]
                else:
                    statuses = [str(s).strip() for s in statuses_raw if str(s).strip()]

                levels_raw = body.get("match_levels") or ["exact_variant", "rsid", "codon_exon", "gene_level"]
                if isinstance(levels_raw, str):
                    levels = [m.strip() for m in levels_raw.split(",") if m.strip()]
                else:
                    levels = [str(m).strip() for m in levels_raw if str(m).strip()]

                options = MatchOptions(
                    vcf_dir=Path(vcf_dir_raw),
                    out_csv=Path(out_csv_raw),
                    incremental=bool(body.get("incremental", False)),
                    pass_only=bool(body.get("pass_only", True)),
                    genome_build=str(body.get("genome_build") or "auto"),
                    statuses=statuses,
                    match_levels=levels,
                    include_exclusions=bool(body.get("include_exclusions", False)),
                    include_mentioned=bool(body.get("include_mentioned", True)),
                )

                try:
                    summary = run_offline_match(active_paths, options)
                except Exception as exc:
                    self._send_json(HTTPStatus.BAD_REQUEST, {"error": str(exc)})
                    return

                if settings_saver is not None:
                    settings_saver(
                        {
                            "data_dir": str(active_paths.root),
                            "vcf_dir": vcf_dir_raw,
                            "out_csv": summary.out_csv,
                            "statuses": ",".join(statuses),
                            "genome_build": options.genome_build,
                        }
                    )

                csv_path = Path(summary.out_csv)
                last_csv_holder["path"] = csv_path
                preview = _read_csv_preview(csv_path, limit=200)

                self._send_json(
                    HTTPStatus.OK,
                    {
                        "summary": {
                            "files_discovered": summary.files_discovered,
                            "files_processed": summary.files_processed,
                            "files_skipped_incremental": summary.files_skipped_incremental,
                            "variants_loaded": summary.variants_loaded,
                            "variants_enriched_offline": summary.variants_enriched_offline,
                            "matches_written": summary.matches_written,
                            "unique_samples_matched": summary.unique_samples_matched,
                            "unique_trials_matched": summary.unique_trials_matched,
                            "out_csv": summary.out_csv,
                            "processed_filenames": summary.processed_filenames,
                        },
                        "preview": preview,
                    },
                )
                return

            # --- Public data sync endpoints (never touch patient VCFs; disabled in --offline-only mode) ---
            if parsed.path.startswith("/api/sync/"):
                if parsed.path == "/api/sync/cancel":
                    cancelled = sync_jobs.request_cancel()
                    self._send_json(HTTPStatus.OK, {"cancel_requested": cancelled})
                    return

                if parsed.path == "/api/sync/build-index":
                    active_paths = self._resolve_paths(body.get("data_dir"))

                    def _run_index(log, cancel_ev, prog):
                        log("Building deterministic trial mutation criteria index (offline, zero LLMs)...")
                        meta = build_trial_criteria_index(active_paths)
                        log(
                            f"Indexed {meta['total_trials_scanned']:,} trials -> "
                            f"{meta['trials_with_genomic_criteria']:,} trials with mutations "
                            f"({meta['total_criteria_rows']:,} criteria rows)."
                        )

                    started = sync_jobs.start("build-index", _run_index)
                    if not started:
                        self._send_json(HTTPStatus.CONFLICT, {"error": "Another sync/index job is already running."})
                        return
                    self._send_json(HTTPStatus.ACCEPTED, {"started": True})
                    return

                if offline_only:
                    self._send_json(
                        HTTPStatus.FORBIDDEN,
                        {"error": "Public Data Sync is disabled in --offline-only mode."},
                    )
                    return

                if parsed.path == "/api/sync/trials":
                    active_paths = self._resolve_paths(body.get("data_dir"))
                    mode = str(body.get("mode") or "incremental").strip().lower()
                    since = str(body.get("since") or "").strip() or None
                    max_pages_raw = body.get("max_pages")
                    max_pages = int(max_pages_raw) if max_pages_raw not in (None, "", 0, "0") else None
                    rate = float(body.get("rate") or 0.5)
                    auto_index = bool(body.get("auto_index", True))
                    if settings_saver is not None:
                        settings_saver({"data_dir": str(active_paths.root)})

                    def _run_sync(log, cancel_ev, prog):
                        adapter = get_adapter("ctgov", active_paths)
                        log(f"Starting ClinicalTrials.gov v2 sync ({mode}, rate={rate} req/s) into {active_paths.root}...")
                        res = adapter.sync(
                            since=since if mode == "since" else None,
                            full=(mode == "full"),
                            resume=(mode != "full"),
                            max_pages=max_pages,
                            rate_limit_rps=rate,
                            on_progress=prog,
                            cancel_event=cancel_ev,
                        )
                        log(
                            f"Sync finished ({res.mode}): fetched {res.studies_fetched:,} studies across "
                            f"{res.pages_fetched} pages. Total in DB: {res.total_studies_in_db:,}. "
                            f"Completed={res.completed}, watermark={res.watermark_date or 'partial (resumable)'}."
                        )
                        if auto_index and res.total_studies_in_db > 0:
                            log("Rebuilding local mutation criteria index...")
                            meta = build_trial_criteria_index(active_paths)
                            log(
                                f"Index ready: {meta['total_criteria_rows']:,} criteria across "
                                f"{meta['trials_with_genomic_criteria']:,} / {meta['total_trials_scanned']:,} trials."
                            )

                    started = sync_jobs.start("sync-trials", _run_sync)
                    if not started:
                        self._send_json(HTTPStatus.CONFLICT, {"error": "Another sync/index job is already running."})
                        return
                    self._send_json(HTTPStatus.ACCEPTED, {"started": True})
                    return

                if parsed.path == "/api/sync/refs":
                    active_paths = self._resolve_paths(body.get("data_dir"))
                    do_hgnc = bool(body.get("hgnc", True))
                    do_civic = bool(body.get("civic", True))
                    do_cv38 = bool(body.get("clinvar_grch38", False))
                    do_cv37 = bool(body.get("clinvar_grch37", False))
                    if settings_saver is not None:
                        settings_saver({"data_dir": str(active_paths.root)})

                    def _run_refs(log, cancel_ev, prog):
                        if do_hgnc and not cancel_ev.is_set():
                            log("Downloading HGNC official human gene nomenclature (~17 MB)...")
                            n = sync_hgnc(active_paths)
                            log(f"HGNC saved: {n:,} approved genes.")
                        if do_civic and not cancel_ev.is_set():
                            log("Downloading CIViC CC0 cancer variant summaries (~0.6 MB)...")
                            n = sync_civic(active_paths)
                            log(f"CIViC saved: {n:,} variant rows.")
                        for flag, bld in ((do_cv38, "grch38"), (do_cv37, "grch37")):
                            if flag and not cancel_ev.is_set():
                                log(f"Downloading NCBI ClinVar {bld.upper()} (~200 MB) and converting to Parquet...")
                                n = sync_clinvar(
                                    active_paths,
                                    build=bld,
                                    on_download_mb=lambda done, tot: log(
                                        f"  ClinVar {bld.upper()}: {done:.0f} / {tot:.0f} MB..."
                                        if tot > 0
                                        else f"  ClinVar {bld.upper()}: {done:.0f} MB..."
                                    ),
                                )
                                log(f"ClinVar {bld.upper()} saved: {n:,} variant rows.")
                        log("Offline reference sync complete.")

                    started = sync_jobs.start("sync-refs", _run_refs)
                    if not started:
                        self._send_json(HTTPStatus.CONFLICT, {"error": "Another sync/index job is already running."})
                        return
                    self._send_json(HTTPStatus.ACCEPTED, {"started": True})
                    return

            self._send_json(HTTPStatus.NOT_FOUND, {"error": "Not found"})

    return ThreadingHTTPServer((host, port), Handler)


def run_ui_server(
    paths: DataPaths,
    *,
    host: str = "127.0.0.1",
    port: int = 8765,
    open_browser: bool = True,
    offline_only: bool = False,
) -> None:
    server = create_server(paths, host=host, port=port, offline_only=offline_only)
    url = f"http://{host}:{server.server_port}/"
    print(f"vcf-join local offline UI running at {url} (Ctrl+C to stop)")
    if open_browser:
        webbrowser.open(url)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()
