#!/usr/bin/env python
"""Build the final machine-readable artifact manifest by scanning all output directories.

Outputs
-------
results/manifests/run_manifest.json
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from trustworthy_grn.config import load_config, resolve_path
from trustworthy_grn.logging_utils import log_run_footer, setup_logger
from trustworthy_grn.manifests import append_to_manifest, artifact_record

CATEGORY_DIRS = {
    "data_raw": "data/raw",
    "data_processed": "data/processed",
    "data_external": "data/external",
    "data_manifests": "data/manifests",
    "results_baseline": "results/baseline",
    "results_stability": "results/stability",
    "results_evaluation": "results/evaluation",
    "results_diagnostics": "results/diagnostics",
    "tables": "tables",
    "figures": "figures",
    "reports": "reports",
    "requirements_lock": None,  # handled explicitly below
}

SKIP_SUFFIXES = {".gitkeep", ".tmp"}


def main() -> None:
    logger = setup_logger("08_build_manifest")
    config = load_config()
    root = resolve_path(config)
    manifest_path = resolve_path(config, "results", "manifests", "run_manifest.json")

    records = []
    for category, rel_dir in CATEGORY_DIRS.items():
        if rel_dir is None:
            continue
        base = root / rel_dir
        if not base.exists():
            continue
        for path in sorted(base.rglob("*")):
            if path.is_dir():
                continue
            if path.name.startswith(".") or path.suffix in SKIP_SUFFIXES:
                continue
            rec = artifact_record(path.relative_to(root), category, producing_script="various (see logs/)", config=None)
            rec["path"] = str(path.relative_to(root))
            records.append(rec)

    lock_file = root / "requirements.lock"
    if lock_file.exists():
        records.append(artifact_record(lock_file.relative_to(root), "environment", producing_script="bootstrap"))

    append_to_manifest(manifest_path, records)
    logger.info("Recorded %d artifacts in manifest.", len(records))
    log_run_footer(logger)


if __name__ == "__main__":
    main()
