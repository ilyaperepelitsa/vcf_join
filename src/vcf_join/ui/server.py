"""Strictly loopback (127.0.0.1) HTTP server serving the offline vcf-join browser UI.

Zero external assets, zero cloud calls, zero telemetry. Runs offline matching locally.
"""

from __future__ import annotations

import csv
import json
import sys
import webbrowser
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any
from urllib.parse import parse_qs, urlparse

from vcf_join.cli import collect_status
from vcf_join.config import DataPaths
from vcf_join.offline.matcher import MatchOptions, run_offline_match

LOOPBACK_HOSTS = frozenset({"127.0.0.1", "localhost", "::1"})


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


def create_server(
    paths: DataPaths,
    *,
    host: str = "127.0.0.1",
    port: int = 8765,
) -> ThreadingHTTPServer:
    """Create a loopback-only ThreadingHTTPServer for the local UI."""
    if host not in LOOPBACK_HOSTS:
        raise ValueError(
            f"Refusing to bind local patient-VCF UI to non-loopback host '{host}'. "
            "Use 127.0.0.1 or localhost."
        )

    index_html = _static_index_path().read_text(encoding="utf-8")
    last_csv_holder: dict[str, Path | None] = {"path": None}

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
                active_paths = DataPaths.from_dir(req_dir) if req_dir else paths
                self._send_json(HTTPStatus.OK, collect_status(active_paths))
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
            if parsed.path != "/api/match":
                self._send_json(HTTPStatus.NOT_FOUND, {"error": "Not found"})
                return

            try:
                length = int(self.headers.get("Content-Length", "0"))
                raw = self.rfile.read(length) if length > 0 else b"{}"
                body = json.loads(raw.decode("utf-8"))
            except Exception as exc:
                self._send_json(HTTPStatus.BAD_REQUEST, {"error": f"Invalid JSON: {exc}"})
                return

            vcf_dir_raw = str(body.get("vcf_dir") or "").strip()
            if not vcf_dir_raw:
                self._send_json(HTTPStatus.BAD_REQUEST, {"error": "Please enter a VCF directory or file path."})
                return

            data_dir_raw = str(body.get("data_dir") or "").strip()
            active_paths = DataPaths.from_dir(data_dir_raw) if data_dir_raw else paths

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

    return ThreadingHTTPServer((host, port), Handler)


def run_ui_server(
    paths: DataPaths,
    *,
    host: str = "127.0.0.1",
    port: int = 8765,
    open_browser: bool = True,
) -> None:
    server = create_server(paths, host=host, port=port)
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
