#!/usr/bin/env pwsh
# Bootstrap the trustworthy_grn Python environment on Windows/PowerShell.
# Preferred interpreter: Python 3.11. Falls back to the newest available
# 3.x interpreter if 3.11 is not installed, and records the deviation in
# reports/environment_report.md (see scripts/00_environment_check.py).

$ErrorActionPreference = "Stop"
Set-Location (Split-Path -Parent $PSScriptRoot)

$pythonCmd = $null
foreach ($candidate in @("py -3.11", "python3.11", "python")) {
    try {
        $parts = $candidate.Split(" ")
        & $parts[0] $parts[1..($parts.Length - 1)] --version > $null 2>&1
        if ($LASTEXITCODE -eq 0) { $pythonCmd = $candidate; break }
    } catch {}
}
if (-not $pythonCmd) { throw "No usable Python interpreter found." }
Write-Host "Using Python launcher: $pythonCmd"

if (-not (Test-Path ".venv")) {
    Invoke-Expression "$pythonCmd -m venv .venv"
}

$venvPython = ".\.venv\Scripts\python.exe"
& $venvPython -m pip install --upgrade pip setuptools wheel
& $venvPython -m pip install -r requirements.in

& $venvPython -m pip freeze > requirements.lock

& $venvPython scripts\00_environment_check.py
