# Build standalone Windows Desktop App (vcf-join-desktop.exe) and CLI (vcf-join.exe)
$ErrorActionPreference = "Stop"

python -m venv .venv-build
.\.venv-build\Scripts\Activate.ps1
python -m pip install --upgrade pip
pip install ".[desktop,dev]"

pyinstaller --clean --noconfirm packaging\vcf_join_desktop.spec
pyinstaller --clean --noconfirm packaging\vcf_join.spec

Write-Host "Smoke-testing executables..."
.\dist\vcf-join.exe --version
.\dist\vcf-join.exe registries
.\dist\vcf-join-desktop.exe --check-file .\dist\desktop_check.json
Get-Content .\dist\desktop_check.json
Remove-Item .\dist\desktop_check.json -Force

Write-Host "Built:"
Write-Host "  Desktop GUI : dist\vcf-join-desktop.exe"
Write-Host "  CLI         : dist\vcf-join.exe"
