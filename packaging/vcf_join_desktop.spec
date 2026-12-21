# -*- mode: python ; coding: utf-8 -*-
"""PyInstaller spec for building the windowed Windows Desktop app (vcf-join-desktop.exe)."""

import sys
from pathlib import Path
from PyInstaller.utils.hooks import collect_all, collect_data_files, collect_submodules

ROOT = Path(SPECPATH).parent
SRC = ROOT / "src"
ICON_PATH = Path(SPECPATH) / "vcf_join.ico"

datas = [
    (str(SRC / "vcf_join" / "ui" / "static" / "index.html"), "vcf_join/ui/static"),
]
binaries = []
hiddenimports = [
    "duckdb",
    "pyarrow",
    "pyarrow.parquet",
    "pyarrow.compute",
]
hiddenimports += collect_submodules("vcf_join")
datas += collect_data_files("duckdb")
datas += collect_data_files("pyarrow")

# Collect pywebview + Windows Edge WebView2 / pythonnet / clr_loader runtime files
webview_pkgs = ["webview"]
if sys.platform == "win32":
    webview_pkgs += ["pythonnet", "clr_loader"]
    hiddenimports += [
        "clr",
        "pythonnet",
        "clr_loader",
        "webview.platforms.winforms",
        "webview.platforms.edgechromium",
    ]

for pkg in webview_pkgs:
    try:
        p_datas, p_binaries, p_hidden = collect_all(pkg)
        datas += p_datas
        binaries += p_binaries
        hiddenimports += p_hidden
    except Exception:
        pass

hiddenimports = sorted(set(hiddenimports))

a = Analysis(
    [str(SRC / "vcf_join" / "desktop.py")],
    pathex=[str(SRC)],
    binaries=binaries,
    datas=datas,
    hiddenimports=hiddenimports,
    hookspath=[],
    hooksconfig={},
    runtime_hooks=[],
    excludes=["matplotlib", "scipy", "pandas", "PyQt5", "PyQt6", "PySide2", "PySide6"],
    noarchive=False,
)

pyz = PYZ(a.pure)

exe = EXE(
    pyz,
    a.scripts,
    a.binaries,
    a.datas,
    [],
    name="vcf-join-desktop",
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=False,
    console=False,  # Windowed Windows desktop app (no black terminal popup)
    icon=str(ICON_PATH) if ICON_PATH.exists() else None,
)
