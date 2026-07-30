#!/usr/bin/env bash
# Bootstrap the trustworthy_grn Python environment (Linux/macOS/Git-Bash on Windows).
# Preferred interpreter: Python 3.11. Falls back to the newest available 3.x
# interpreter and records the deviation in reports/environment_report.md.
set -euo pipefail
cd "$(dirname "$0")/.."

PYTHON_BIN=""
for candidate in python3.11 python3 python; do
    if command -v "$candidate" >/dev/null 2>&1; then
        PYTHON_BIN="$candidate"
        break
    fi
done
if [ -z "$PYTHON_BIN" ]; then
    echo "No usable Python interpreter found." >&2
    exit 1
fi
echo "Using Python interpreter: $PYTHON_BIN ($($PYTHON_BIN --version))"

if [ ! -d ".venv" ]; then
    "$PYTHON_BIN" -m venv .venv
fi

VENV_PY=".venv/Scripts/python.exe"
if [ ! -f "$VENV_PY" ]; then
    VENV_PY=".venv/bin/python"
fi

"$VENV_PY" -m pip install --upgrade pip setuptools wheel
"$VENV_PY" -m pip install -r requirements.in
"$VENV_PY" -m pip freeze > requirements.lock
"$VENV_PY" scripts/00_environment_check.py
