"""I/O helpers: checksums, atomic writes, and AnnData load/save wrappers."""

from __future__ import annotations

import hashlib
import json
import os
import tempfile
from pathlib import Path
from typing import Any


def sha256_file(path: str | Path, chunk_size: int = 1 << 20) -> str:
    """Compute the SHA-256 checksum of a file, streaming to bound memory use."""
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"Cannot checksum missing file: {path}")
    digest = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(chunk_size), b""):
            digest.update(chunk)
    return digest.hexdigest()


def atomic_write_bytes(path: str | Path, data: bytes) -> None:
    """Write bytes to ``path`` atomically via a temp file + rename."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(dir=path.parent, prefix=f".{path.name}.", suffix=".tmp")
    try:
        with os.fdopen(fd, "wb") as fh:
            fh.write(data)
        os.replace(tmp_name, path)
    finally:
        if os.path.exists(tmp_name):
            os.remove(tmp_name)


def atomic_write_json(path: str | Path, obj: Any, indent: int = 2) -> None:
    """Write a JSON-serialisable object to ``path`` atomically."""
    atomic_write_bytes(path, json.dumps(obj, indent=indent, default=str).encode("utf-8"))


def read_json(path: str | Path) -> Any:
    """Read a JSON file."""
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def file_size_bytes(path: str | Path) -> int:
    """Return the size in bytes of an existing file."""
    return Path(path).stat().st_size
