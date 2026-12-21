# Build standalone Windows vcf-join.exe locally with PyInstaller
$ErrorActionPreference = "Stop"

python -m venv .venv-build
.\.venv-build\Scripts\Activate.ps1
python -m pip install --upgrade pip
pip install ".[dev]"
pyinstaller --clean --noconfirm packaging\vcf_join.spec

Write-Host "Built executable: dist\vcf-join.exe"
.\dist\vcf-join.exe --version
