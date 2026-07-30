#!/usr/bin/env bash
# One-command execution of the full trustworthy_grn pilot pipeline.
set -euo pipefail
cd "$(dirname "$0")/.."

VENV_PY=".venv/Scripts/python.exe"
if [ ! -f "$VENV_PY" ]; then VENV_PY=".venv/bin/python"; fi
if [ ! -f "$VENV_PY" ]; then
    echo "Virtual environment not found; running bootstrap first."
    bash scripts/bootstrap.sh
fi

mkdir -p logs
MASTER_LOG="logs/run_all_master.log"
echo "=== run_all.sh started $(date -Iseconds) ===" >> "$MASTER_LOG"

STAGES=(
    "scripts/00_environment_check.py"
    "scripts/01_download_data.py"
    "scripts/02_audit_metadata.py"
    "scripts/03_preprocess.py"
    "scripts/04_select_population.py"
    "scripts/05_baseline_grn.py"
    "scripts/06_pilot_stability.py"
    "scripts/07_summarize_results.py"
    "scripts/09_held_out_evaluation.py"
    "scripts/08_build_manifest.py"
)

for stage in "${STAGES[@]}"; do
    echo ">>> Running $stage"
    echo "--- $stage : $(date -Iseconds) ---" >> "$MASTER_LOG"
    if ! "$VENV_PY" "$stage" 2>&1 | tee -a "$MASTER_LOG"; then
        echo "FAILED at $stage. Stopping; completed checkpoints are preserved."
        exit 1
    fi
done

echo "All stages completed successfully."
