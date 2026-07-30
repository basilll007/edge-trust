"""Machine-readable provenance manifest builder.

Accumulates one record per produced artifact (path, category, size,
checksum, producing script, status) and writes results/manifests/run_manifest.json.
"""

from __future__ import annotations

import logging
import time
from pathlib import Path

from .io import atomic_write_json, file_size_bytes, read_json, sha256_file

logger = logging.getLogger(__name__)


def artifact_record(
    path: Path,
    category: str,
    producing_script: str,
    config: dict | None = None,
    status: str = "ok",
) -> dict:
    """Build one manifest record for an artifact that already exists on disk."""
    if not path.exists():
        return {
            "path": str(path),
            "category": category,
            "producing_script": producing_script,
            "status": "missing",
            "checked_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
        }
    return {
        "path": str(path),
        "category": category,
        "size_bytes": file_size_bytes(path),
        "sha256": sha256_file(path),
        "created_at": time.strftime("%Y-%m-%dT%H:%M:%S", time.localtime(path.stat().st_mtime)),
        "producing_script": producing_script,
        "config_snapshot": {k: config[k] for k in sorted(config)} if config else None,
        "status": status,
    }


def append_to_manifest(manifest_path: Path, records: list[dict]) -> None:
    """Append artifact records to the shared run manifest, deduping by path."""
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    if manifest_path.exists():
        manifest = read_json(manifest_path)
    else:
        manifest = {"artifacts": []}

    by_path = {r["path"]: r for r in manifest.get("artifacts", [])}
    for rec in records:
        by_path[rec["path"]] = rec
    manifest["artifacts"] = list(by_path.values())
    manifest["updated_at"] = time.strftime("%Y-%m-%dT%H:%M:%S")

    atomic_write_json(manifest_path, manifest)
    logger.info("Manifest updated: %s (%d artifacts total)", manifest_path, len(manifest["artifacts"]))
