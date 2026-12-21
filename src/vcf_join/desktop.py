"""Native Windows/macOS/Linux Desktop launcher for vcf-join.

Opens a native Edge WebView2 desktop window (via pywebview) backed by a strictly
loopback (127.0.0.1) local server, with native OS Folder/Save dialogs and
persistent user settings. Automatically falls back to the system browser if
WebView2 / pywebview is unavailable on locked-down systems.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import threading
import webbrowser
from pathlib import Path
from typing import Any

from vcf_join import __version__
from vcf_join.config import DataPaths
from vcf_join.ui.server import create_server


def default_settings_path() -> Path:
    """Return per-user settings file location (Windows AppData / XDG config)."""
    if sys.platform == "win32":
        base = Path(os.environ.get("LOCALAPPDATA") or (Path.home() / "AppData" / "Local"))
        return base / "vcf-join" / "settings.json"
    base = Path(os.environ.get("XDG_CONFIG_HOME") or (Path.home() / ".config"))
    return base / "vcf-join" / "settings.json"


def default_data_dir() -> Path:
    """Resolve default local Parquet data folder.

    Supports portable deployment: if a `data` directory already exists next to the
    bundled executable (e.g. copied onto an air-gapped lab workstation or USB drive),
    use it automatically. Otherwise use %LOCALAPPDATA%\\vcf-join\\data on Windows.
    """
    if getattr(sys, "frozen", False):
        exe_dir = Path(sys.executable).resolve().parent
        portable_data = exe_dir / "data"
        if portable_data.exists():
            return portable_data
    cwd_data = Path.cwd() / "data"
    if cwd_data.exists():
        return cwd_data
    if sys.platform == "win32":
        base = Path(os.environ.get("LOCALAPPDATA") or (Path.home() / "AppData" / "Local"))
        return base / "vcf-join" / "data"
    return Path.home() / ".local" / "share" / "vcf-join" / "data"


def load_desktop_settings() -> dict[str, Any]:
    path = default_settings_path()
    if not path.exists():
        return {}
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else {}
    except Exception:
        return {}


def save_desktop_settings(updates: dict[str, Any]) -> dict[str, Any]:
    path = default_settings_path()
    current = load_desktop_settings()
    current.update({k: v for k, v in updates.items() if v is not None})
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(current, indent=2, sort_keys=True), encoding="utf-8")
    os.replace(tmp, path)
    return current


def _pick_folder_tkinter(initial_dir: str = "") -> str | None:
    try:
        import tkinter as tk
        from tkinter import filedialog

        root = tk.Tk()
        root.withdraw()
        root.attributes("-topmost", True)
        chosen = filedialog.askdirectory(initialdir=initial_dir or str(Path.home()))
        root.destroy()
        return chosen or None
    except Exception:
        return None


def _pick_save_csv_tkinter(initial_dir: str = "", default_name: str = "vcf_join_matches.csv") -> str | None:
    try:
        import tkinter as tk
        from tkinter import filedialog

        root = tk.Tk()
        root.withdraw()
        root.attributes("-topmost", True)
        chosen = filedialog.asksaveasfilename(
            initialdir=initial_dir or str(Path.home()),
            initialfile=default_name,
            defaultextension=".csv",
            filetypes=[("CSV files", "*.csv"), ("All files", "*.*")],
        )
        root.destroy()
        return chosen or None
    except Exception:
        return None


def launch_desktop(
    *,
    data_dir: Path | None = None,
    offline_only: bool = False,
    browser_fallback: bool = False,
) -> None:
    """Start the loopback server and open the native Desktop window (or browser fallback)."""
    saved = load_desktop_settings()
    resolved_dir = data_dir or Path(saved.get("data_dir") or default_data_dir())
    paths = DataPaths.from_dir(resolved_dir)
    paths.ensure_dirs()

    window_holder: dict[str, Any] = {"window": None}

    def pick_folder(initial_dir: str = "") -> str | None:
        win = window_holder["window"]
        if win is not None:
            try:
                import webview

                dlg_type = getattr(webview, "FileDialog", None)
                folder_mode = dlg_type.FOLDER if dlg_type is not None else webview.FOLDER_DIALOG
                res = win.create_file_dialog(folder_mode, directory=initial_dir or str(Path.home()))
                if res:
                    return str(res[0])
                return None
            except Exception:
                pass
        return _pick_folder_tkinter(initial_dir)

    def pick_save_csv(initial_dir: str = "", default_name: str = "vcf_join_matches.csv") -> str | None:
        win = window_holder["window"]
        if win is not None:
            try:
                import webview

                dlg_type = getattr(webview, "FileDialog", None)
                save_mode = dlg_type.SAVE if dlg_type is not None else webview.SAVE_DIALOG
                res = win.create_file_dialog(
                    save_mode,
                    directory=initial_dir or str(Path.home()),
                    save_filename=default_name,
                    file_types=("CSV Files (*.csv)", "All files (*.*)"),
                )
                if isinstance(res, (list, tuple)) and res:
                    return str(res[0])
                if isinstance(res, str) and res:
                    return res
                return None
            except Exception:
                pass
        return _pick_save_csv_tkinter(initial_dir, default_name)

    server = create_server(
        paths,
        host="127.0.0.1",
        port=0,
        offline_only=offline_only,
        desktop_mode=True,
        folder_picker=pick_folder,
        save_csv_picker=pick_save_csv,
        settings_loader=load_desktop_settings,
        settings_saver=save_desktop_settings,
    )
    url = f"http://127.0.0.1:{server.server_port}/"
    server_thread = threading.Thread(target=server.serve_forever, daemon=True)
    server_thread.start()

    try:
        if not browser_fallback:
            try:
                import webview

                win = webview.create_window(
                    title=f"vcf-join v{__version__} — Offline Clinical Trial Matcher",
                    url=url,
                    width=1320,
                    height=880,
                    min_size=(960, 640),
                    confirm_close=False,
                )
                window_holder["window"] = win
                webview.start()
                return
            except Exception:
                # Graceful fallback on locked-down machines without WebView2 / GUI backend
                pass

        webbrowser.open(url)
        try:
            server_thread.join()
        except KeyboardInterrupt:
            pass
    finally:
        server.shutdown()
        server.server_close()


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        prog="vcf-join-desktop",
        description="Launch vcf-join native desktop application (strictly local 127.0.0.1).",
    )
    parser.add_argument("--data-dir", type=Path, default=None, help="Local Parquet data directory.")
    parser.add_argument(
        "--offline-only",
        action="store_true",
        help="Disable the Public Data Sync tab (for strictly air-gapped institutional machines).",
    )
    parser.add_argument(
        "--browser",
        action="store_true",
        help="Open in the default web browser instead of a native desktop window.",
    )
    parser.add_argument(
        "--check",
        action="store_true",
        help="Verify desktop launcher dependencies and exit (used by CI smoke tests).",
    )
    parser.add_argument(
        "--check-file",
        type=Path,
        default=None,
        help="Write --check JSON diagnostics to a file (useful for Windows console=False binaries).",
    )
    parser.add_argument("--version", action="version", version=f"vcf-join-desktop {__version__}")
    args = parser.parse_args(argv)

    if args.check or args.check_file is not None:
        has_webview = False
        try:
            import webview  # noqa: F401

            has_webview = True
        except Exception:
            pass
        payload = json.dumps(
            {
                "app": "vcf-join-desktop",
                "version": __version__,
                "platform": sys.platform,
                "pywebview_available": has_webview,
                "default_data_dir": str(default_data_dir()),
            },
            indent=2,
        )
        if args.check_file is not None:
            args.check_file.parent.mkdir(parents=True, exist_ok=True)
            args.check_file.write_text(payload, encoding="utf-8")
        else:
            print(payload)
        return

    launch_desktop(
        data_dir=args.data_dir,
        offline_only=args.offline_only,
        browser_fallback=args.browser,
    )


if __name__ == "__main__":
    main()
