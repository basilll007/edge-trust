"""Configuration loading utilities.

All scripts must load configuration through :func:`load_config` rather than
hard-coding constants, so that every stochastic or structural choice is
traceable to a single YAML source of truth.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import yaml

PROJECT_ROOT = Path(__file__).resolve().parents[2]


def _deep_merge(base: dict[str, Any], override: dict[str, Any]) -> dict[str, Any]:
    """Recursively merge ``override`` into ``base``, returning a new dict."""
    merged = dict(base)
    for key, value in override.items():
        if key in merged and isinstance(merged[key], dict) and isinstance(value, dict):
            merged[key] = _deep_merge(merged[key], value)
        else:
            merged[key] = value
    return merged


def load_config(
    pilot_path: str | Path = "config/pilot.yaml",
    default_path: str | Path = "config/default.yaml",
    root: Path | None = None,
) -> dict[str, Any]:
    """Load and merge default and pilot configuration files.

    Parameters
    ----------
    pilot_path, default_path:
        Paths relative to the project root (or absolute).
    root:
        Project root override. Defaults to the repository root inferred from
        this file's location, which is robust to the current working
        directory a script happens to be launched from.

    Returns
    -------
    Merged configuration dictionary. Pilot values take precedence over
    defaults.
    """
    base_dir = root or PROJECT_ROOT
    default_file = base_dir / default_path
    pilot_file = base_dir / pilot_path

    if not default_file.exists():
        raise FileNotFoundError(f"Default config not found: {default_file}")
    if not pilot_file.exists():
        raise FileNotFoundError(f"Pilot config not found: {pilot_file}")

    with open(default_file, encoding="utf-8") as fh:
        default_cfg = yaml.safe_load(fh) or {}
    with open(pilot_file, encoding="utf-8") as fh:
        pilot_cfg = yaml.safe_load(fh) or {}

    merged = _deep_merge(default_cfg, pilot_cfg)
    merged["_project_root"] = str(base_dir)
    return merged


def resolve_path(config: dict[str, Any], *parts: str) -> Path:
    """Resolve a path relative to the project root recorded in ``config``."""
    root = Path(config.get("_project_root", PROJECT_ROOT))
    return root.joinpath(*parts)
