# -*- mode: python ; coding: utf-8 -*-
"""PyInstaller spec for building standalone vcf-join executable (Windows/Linux/macOS)."""

from pathlib import Path
from PyInstaller.utils.hooks import collect_data_files, collect_submodules

ROOT = Path(SPECPATH).parent
SRC = ROOT / "src"

datas = [
    (str(SRC / "vcf_join" / "ui" / "static" / "index.html"), "vcf_join/ui/static"),
]
datas += collect_data_files("duckdb")
datas += collect_data_files("pyarrow")

hiddenimports = [
    "duckdb",
    "pyarrow",
    "pyarrow.parquet",
    "pyarrow.compute",
]
hiddenimports += collect_submodules("vcf_join")

a = Analysis(
    [str(SRC / "vcf_join" / "__main__.py")],
    pathex=[str(SRC)],
    binaries=[],
    datas=datas,
    hiddenimports=hiddenimports,
    hookspath=[],
    hooksconfig={},
    runtime_hooks=[],
    excludes=["tkinter", "matplotlib", "scipy", "pandas"],
    noarchive=False,
)

pyz = PYZ(a.pure)

exe = EXE(
    pyz,
    a.scripts,
    a.binaries,
    a.datas,
    [],
    name="vcf-join",
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=False,
    console=True,
)
