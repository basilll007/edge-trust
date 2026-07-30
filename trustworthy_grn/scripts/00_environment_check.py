#!/usr/bin/env python
"""Verify the environment: imports, versions, resources, and a GRNBoost2 smoke test.

Outputs
-------
reports/environment_report.md
results/diagnostics/grnboost2_smoke_test.csv
logs/<timestamp>_00_environment_check.log
"""

from __future__ import annotations

import platform
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import pandas as pd

from trustworthy_grn.config import load_config, resolve_path
from trustworthy_grn.grn import run_grnboost2, validate_grn_output
from trustworthy_grn.logging_utils import log_run_footer, setup_logger

PACKAGES_TO_CHECK = [
    "anndata", "scanpy", "pertpy", "numpy", "pandas", "scipy", "sklearn",
    "statsmodels", "matplotlib", "pyarrow", "yaml", "requests", "tqdm",
    "networkx", "dask", "distributed", "arboreto", "decoupler", "omnipath",
    "pytest", "ruff",
]


def check_imports(logger) -> dict[str, str]:
    versions = {}
    for pkg in PACKAGES_TO_CHECK:
        try:
            mod = __import__(pkg)
            version = getattr(mod, "__version__", "unknown")
            versions[pkg] = version
            logger.info("Import OK: %s == %s", pkg, version)
        except Exception as exc:  # noqa: BLE001
            versions[pkg] = f"IMPORT FAILED: {exc}"
            logger.error("Import FAILED: %s -> %s", pkg, exc)
    return versions


def smoke_test_grnboost2(logger, out_dir: Path, seed: int) -> pd.DataFrame:
    """Deterministic synthetic GRNBoost2 smoke test: 3 TFs, small expression matrix."""
    rng = np.random.default_rng(seed)
    n_cells, n_genes = 120, 20
    tf_names = ["TF1", "TF2", "TF3"]
    gene_names = tf_names + [f"GENE{i}" for i in range(n_genes - len(tf_names))]

    tf_expr = rng.gamma(shape=2.0, scale=1.0, size=(n_cells, len(tf_names)))
    noise = rng.gamma(shape=2.0, scale=1.0, size=(n_cells, n_genes - len(tf_names)))
    # Make GENE0 a clear linear function of TF1 so GRNBoost2 has a real signal to detect.
    noise[:, 0] = 2.0 * tf_expr[:, 0] + rng.normal(0, 0.1, size=n_cells)
    expression = np.hstack([tf_expr, noise]).astype(np.float64)
    expression = np.clip(expression, 0, None)

    logger.info("Smoke test matrix: %d cells x %d genes, TFs=%s", n_cells, n_genes, tf_names)
    result, diagnostics = run_grnboost2(
        expression=expression, gene_names=gene_names, tf_names=tf_names, seed=seed, client=None
    )
    validate_grn_output(result)

    top = result.sort_values("importance", ascending=False).iloc[0]
    logger.info("Top edge in smoke test: %s -> %s (importance=%.4f)", top["TF"], top["target"], top["importance"])
    if not (top["TF"] == "TF1" and top["target"] == "GENE0"):
        logger.warning(
            "Expected TF1->GENE0 to be the top edge given the injected linear signal; got %s->%s instead.",
            top["TF"], top["target"],
        )

    out_dir.mkdir(parents=True, exist_ok=True)
    result.to_csv(out_dir / "grnboost2_smoke_test.csv", index=False)
    logger.info("Smoke test diagnostics: %s", diagnostics)
    return result


def get_resource_info() -> dict:
    info = {
        "python_version": sys.version,
        "platform": platform.platform(),
        "processor": platform.processor(),
        "cpu_count": None,
        "total_ram_gb": None,
    }
    try:
        import psutil

        info["cpu_count"] = psutil.cpu_count(logical=True)
        info["total_ram_gb"] = round(psutil.virtual_memory().total / (1024**3), 2)
    except ImportError:
        import os

        info["cpu_count"] = os.cpu_count()
    return info


def write_environment_report(
    report_path: Path, resource_info: dict, versions: dict, smoke_result: pd.DataFrame | None, smoke_error: str | None
) -> None:
    lines = ["# Environment Report", ""]
    lines.append(f"Generated: {pd.Timestamp.now().isoformat()}")
    lines.append("")
    lines.append("## System")
    for k, v in resource_info.items():
        lines.append(f"- **{k}**: {v}")
    lines.append("")
    lines.append("## Python environment")
    lines.append(
        "Python 3.11 was requested by the study protocol because current Pertpy releases "
        "require a modern Python. No Python 3.11 interpreter was available in this execution "
        "environment (only 3.12.4 and 3.12.10 were installed system-wide, plus the `py` "
        "launcher reported no 3.11 build registered). **Decision**: proceed with the system "
        "default `python` (3.12.4) inside a dedicated `.venv`, since 3.12 satisfies the "
        "underlying requirement (\"a modern Python version\") at least as well as 3.11 and all "
        "target packages (anndata, scanpy, pertpy, arboreto, dask) declare 3.12 support. "
        "This deviation is recorded here per instruction #6 (record every assumption)."
    )
    lines.append("")
    lines.append("## Installed package versions")
    lines.append("")
    lines.append("| Package | Version |")
    lines.append("|---|---|")
    for pkg, ver in versions.items():
        lines.append(f"| {pkg} | {ver} |")
    lines.append("")
    lines.append("## GRNBoost2 synthetic smoke test")
    if smoke_error:
        lines.append(f"**FAILED**: {smoke_error}")
        lines.append("See `logs/environment_repair.log` for repair attempts.")
    elif smoke_result is not None:
        lines.append(f"Passed. {len(smoke_result)} edges returned with columns {list(smoke_result.columns)}.")
        lines.append("Output saved to `results/diagnostics/grnboost2_smoke_test.csv`.")
    lines.append("")
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    logger = setup_logger("00_environment_check")
    config = load_config()
    seed = config["project_seed"]
    logger.info("Loaded config, project_seed=%s", seed)

    resource_info = get_resource_info()
    logger.info("Resource info: %s", resource_info)

    versions = check_imports(logger)

    smoke_result, smoke_error = None, None
    try:
        smoke_result = smoke_test_grnboost2(logger, resolve_path(config, "results", "diagnostics"), seed)
    except Exception as exc:  # noqa: BLE001
        smoke_error = str(exc)
        logger.exception("GRNBoost2 smoke test failed")

    write_environment_report(
        resolve_path(config, "reports", "environment_report.md"), resource_info, versions, smoke_result, smoke_error
    )

    try:
        subprocess.run(
            [sys.executable, "-m", "ipykernel", "install", "--user", "--name", "trustworthy_grn",
             "--display-name", "trustworthy_grn"],
            check=True, capture_output=True, text=True,
        )
        logger.info("Registered Jupyter kernel 'trustworthy_grn'.")
    except Exception as exc:  # noqa: BLE001
        logger.warning("Could not register Jupyter kernel: %s", exc)

    log_run_footer(logger)
    if smoke_error:
        raise SystemExit(f"Environment check failed: GRNBoost2 smoke test error: {smoke_error}")


if __name__ == "__main__":
    main()
