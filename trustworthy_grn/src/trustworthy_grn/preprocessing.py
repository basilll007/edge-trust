"""QC and preprocessing utilities.

Design constraints imposed by the study protocol:
  * raw counts must be preserved in an explicit layer whenever available;
  * data must not be normalized or log-transformed twice;
  * biological condition must not be regressed out;
  * donors must not be batch-integrated away (we are studying donor variation).
"""

from __future__ import annotations

import logging

import anndata as ad
import numpy as np
import scanpy as sc

logger = logging.getLogger(__name__)


def detect_expression_state(adata: ad.AnnData) -> dict:
    """Diagnose whether ``adata.X`` holds raw counts, normalized, or log data.

    Uses numerical evidence (integrality, min/max range, row-sum variance)
    rather than assuming metadata is correct.
    """
    X = adata.X
    sample = X[: min(200, X.shape[0])]
    if hasattr(sample, "toarray"):
        sample = sample.toarray()
    sample = np.asarray(sample)

    is_integer_like = np.allclose(sample, np.round(sample), atol=1e-6)
    max_val = float(np.nanmax(sample)) if sample.size else float("nan")
    min_val = float(np.nanmin(sample)) if sample.size else float("nan")
    row_sums = sample.sum(axis=1)
    row_sum_cv = float(np.std(row_sums) / np.mean(row_sums)) if np.mean(row_sums) > 0 else float("nan")

    if is_integer_like and min_val >= 0:
        state = "raw_counts"
    elif max_val < 50 and min_val >= 0:
        state = "log_transformed"
    elif min_val < 0:
        state = "scaled"
    else:
        state = "normalized_non_log"

    result = {
        "state": state,
        "is_integer_like": bool(is_integer_like),
        "min_val": min_val,
        "max_val": max_val,
        "row_sum_cv": row_sum_cv,
        "has_raw_layer": adata.raw is not None,
        "layers": list(adata.layers.keys()),
    }
    logger.info("Expression-state diagnostics: %s", result)
    return result


def ensure_raw_counts_layer(adata: ad.AnnData, expression_state: dict) -> ad.AnnData:
    """Ensure a `counts` layer with raw integer counts exists, if derivable.

    If ``adata.X`` already holds raw counts, they are copied into
    ``layers["counts"]``. If ``adata.raw`` holds counts, those are used
    instead. Otherwise, no layer is fabricated and the fact is logged.
    """
    if "counts" in adata.layers:
        logger.info("Raw counts layer already present.")
        return adata

    if expression_state["state"] == "raw_counts":
        adata.layers["counts"] = adata.X.copy()
        logger.info("Copied adata.X (raw counts) into layers['counts'].")
    elif adata.raw is not None:
        raw_X = adata.raw.X
        sample = raw_X[: min(200, raw_X.shape[0])]
        if hasattr(sample, "toarray"):
            sample = sample.toarray()
        if np.allclose(sample, np.round(sample), atol=1e-6):
            adata.layers["counts"] = adata.raw.to_adata().X.copy()
            logger.info("Copied adata.raw.X (raw counts) into layers['counts'].")
        else:
            logger.warning("adata.raw.X does not look like raw counts; no counts layer created.")
    else:
        logger.warning("No raw-count source found; proceeding without a counts layer.")
    return adata


def basic_qc(
    adata: ad.AnnData,
    min_genes_per_cell: int = 200,
    min_cells_per_gene: int = 3,
    mito_prefix: str = "MT-",
) -> ad.AnnData:
    """Make gene names unique, filter low-quality cells/genes, and compute QC metrics.

    Operates in place on a copy and returns it. Mitochondrial percentage is
    computed only if genes matching ``mito_prefix`` are present in ``var_names``.
    """
    adata = adata.copy()
    adata.var_names_make_unique()

    n_cells_before, n_genes_before = adata.shape
    sc.pp.filter_cells(adata, min_genes=min_genes_per_cell)
    sc.pp.filter_genes(adata, min_cells=min_cells_per_gene)
    logger.info(
        "QC filtering: cells %d -> %d, genes %d -> %d",
        n_cells_before,
        adata.n_obs,
        n_genes_before,
        adata.n_vars,
    )

    adata.var["mt"] = adata.var_names.str.upper().str.startswith(mito_prefix)
    n_mito = int(adata.var["mt"].sum())
    if n_mito > 0:
        sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
        logger.info("Computed mitochondrial QC metrics using %d MT genes.", n_mito)
    else:
        sc.pp.calculate_qc_metrics(adata, percent_top=None, log1p=False, inplace=True)
        adata.obs["pct_counts_mt"] = np.nan
        logger.warning("No mitochondrial genes found with prefix '%s'; pct_counts_mt set to NaN.", mito_prefix)

    empty_cells = int((adata.obs["total_counts"] == 0).sum())
    if empty_cells:
        logger.warning("%d cells have zero total counts after filtering.", empty_cells)

    return adata


def normalize_log1p(adata: ad.AnnData, target_sum: float | None = None) -> ad.AnnData:
    """Create `layers['lognorm']` via normalize_total + log1p, without touching raw counts.

    Guards against double normalization: if a `lognorm` layer already exists
    this is a no-op (logged, not silently skipped-and-forgotten).
    """
    if "lognorm" in adata.layers:
        logger.warning("layers['lognorm'] already exists; skipping to avoid double normalization.")
        return adata

    source = adata.layers["counts"] if "counts" in adata.layers else adata.X
    tmp = adata.copy()
    tmp.X = source.copy()
    sc.pp.normalize_total(tmp, target_sum=target_sum)
    sc.pp.log1p(tmp)
    adata.layers["lognorm"] = tmp.X
    logger.info("Created layers['lognorm'] via normalize_total(target_sum=%s) + log1p.", target_sum)
    return adata
