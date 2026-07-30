#!/usr/bin/env pwsh
# One-command execution of the full trustworthy_grn pilot pipeline.
$ErrorActionPreference = "Stop"
Set-Location (Split-Path -Parent $PSScriptRoot)

$venvPython = ".\.venv\Scripts\python.exe"
if (-not (Test-Path $venvPython)) {
    Write-Host "Virtual environment not found; running bootstrap first."
    & .\scripts\bootstrap.ps1
}

$stages = @(
    "scripts\00_environment_check.py",
    "scripts\01_download_data.py",
    "scripts\02_audit_metadata.py",
    "scripts\03_preprocess.py",
    "scripts\04_select_population.py",
    "scripts\05_baseline_grn.py",
    "scripts\06_pilot_stability.py",
    "scripts\07_summarize_results.py",
    "scripts\09_held_out_evaluation.py",
    "scripts\08_build_manifest.py"
)

New-Item -ItemType Directory -Force -Path "logs" | Out-Null
$masterLog = "logs\run_all_master.log"
"=== run_all.ps1 started $(Get-Date -Format o) ===" | Out-File -FilePath $masterLog -Append

foreach ($stage in $stages) {
    Write-Host ">>> Running $stage"
    "--- $stage : $(Get-Date -Format o) ---" | Out-File -FilePath $masterLog -Append
    & $venvPython $stage 2>&1 | Tee-Object -FilePath $masterLog -Append
    if ($LASTEXITCODE -ne 0) {
        Write-Host "FAILED at $stage (exit code $LASTEXITCODE). Stopping; completed checkpoints are preserved."
        exit $LASTEXITCODE
    }
}

Write-Host "All stages completed successfully."
