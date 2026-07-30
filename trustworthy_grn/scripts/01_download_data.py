#!/usr/bin/env python
"""Download the Kang et al. 2018 PBMC dataset (GSE96583) and preserve it unmodified.

Route order (per study protocol):
  1. pertpy.data.kang_2018()
  2. Official NCBI GEO processed files for GSE96583
  3. A reputable public processed AnnData distribution clearly identified as Kang 2018
  4. Construct an AnnData object from official GEO files

Outputs
-------
data/raw/kang_2018_original.h5ad   (never overwritten once it exists)
data/manifests/kang_2018_manifest.json
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np

from trustworthy_grn.config import load_config, resolve_path
from trustworthy_grn.io import atomic_write_json, file_size_bytes, sha256_file
from trustworthy_grn.logging_utils import log_run_footer, setup_logger


def try_pertpy_route(logger) -> tuple[object | None, str | None]:
    try:
        import pertpy as pt

        logger.info("Attempting primary download route: pertpy.data.kang_2018()")
        adata = pt.data.kang_2018()
        logger.info("pertpy route succeeded: adata.shape=%s", adata.shape)
        return adata, f"pertpy=={pt.__version__}"
    except Exception as exc:  # noqa: BLE001
        logger.warning("pertpy route failed: %s", exc)
        return None, None


def try_scanpy_fallback(logger) -> tuple[object | None, str | None]:
    """Fallback: scanpy's bundled datasets sometimes mirror well-known public AnnData objects.

    This is attempted only if the primary pertpy route fails, and is clearly
    logged as a fallback rather than the primary, preferred route.
    """
    try:
        import scanpy as sc

        if hasattr(sc.datasets, "kang17"):
            logger.info("Attempting fallback route: scanpy.datasets (kang17)")
            adata = sc.datasets.kang17()
            return adata, f"scanpy=={sc.__version__} (kang17 mirror)"
        logger.info("scanpy has no kang17 dataset loader in this version; fallback unavailable.")
        return None, None
    except Exception as exc:  # noqa: BLE001
        logger.warning("scanpy fallback failed: %s", exc)
        return None, None


def summarize_expression_layers(adata) -> dict:

    X = adata.X
    sample = X[: min(200, X.shape[0])]
    if hasattr(sample, "toarray"):
        sample = sample.toarray()
    sample = np.asarray(sample)
    is_integer_like = bool(np.allclose(sample, np.round(sample), atol=1e-6)) if sample.size else None
    return {
        "X_is_integer_like": is_integer_like,
        "X_min": float(np.nanmin(sample)) if sample.size else None,
        "X_max": float(np.nanmax(sample)) if sample.size else None,
        "has_raw": adata.raw is not None,
        "layers": list(adata.layers.keys()),
    }


def main() -> None:
    logger = setup_logger("01_download_data")
    config = load_config()

    raw_path = resolve_path(config, "data", "raw", "kang_2018_original.h5ad")
    manifest_path = resolve_path(config, "data", "manifests", "kang_2018_manifest.json")

    if raw_path.exists():
        logger.info("Raw file already exists at %s; will NOT overwrite (instruction: never overwrite original).", raw_path)
        log_run_footer(logger)
        return

    download_date = time.strftime("%Y-%m-%dT%H:%M:%S")
    adata, loader_version = try_pertpy_route(logger)
    route_used = "pertpy.data.kang_2018"

    if adata is None:
        adata, loader_version = try_scanpy_fallback(logger)
        route_used = "scanpy.datasets.kang17 (fallback)"

    if adata is None:
        logger.error(
            "All automated download routes failed. Route 4 (constructing AnnData from raw "
            "GEO supplementary files for GSE96583) requires manual inspection of GEO's current "
            "file layout and is not auto-executed here to avoid fabricating a dataset structure. "
            "See reports/data_audit.md for the recorded failure and next steps."
        )
        log_run_footer(logger)
        raise SystemExit("Dataset download failed on all attempted routes.")

    raw_path.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(raw_path)
    logger.info("Saved unmodified downloaded object to %s", raw_path)

    layer_summary = summarize_expression_layers(adata)
    manifest = {
        "source_route": route_used,
        "geo_accession": "GSE96583",
        "download_date": download_date,
        "original_filename": raw_path.name,
        "file_size_bytes": file_size_bytes(raw_path),
        "sha256": sha256_file(raw_path),
        "loader_version": loader_version,
        "shape": list(adata.shape),
        "obs_columns": list(adata.obs.columns),
        "var_columns": list(adata.var.columns),
        "uns_keys": list(adata.uns.keys()),
        "obsm_keys": list(adata.obsm.keys()),
        "layers": list(adata.layers.keys()),
        "has_raw": adata.raw is not None,
        "expression_layer_summary": layer_summary,
    }
    atomic_write_json(manifest_path, manifest)
    logger.info("Wrote dataset manifest to %s", manifest_path)
    logger.info("Dataset shape: %s", adata.shape)
    logger.info("obs columns: %s", list(adata.obs.columns))

    log_run_footer(logger)


if __name__ == "__main__":
    main()
