#!/usr/bin/env python
"""Preprocess the raw Kang 2018 dataset: QC, raw-counts preservation, normalization, figures.

Outputs
-------
data/processed/kang_2018_processed.h5ad
figures/qc/*.{png,pdf}
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import anndata as ad
import scanpy as sc

from trustworthy_grn.config import load_config, resolve_path
from trustworthy_grn.logging_utils import log_run_footer, setup_logger
from trustworthy_grn.metadata import audit_obs
from trustworthy_grn.plotting import bar_counts_figure, hist_figure, save_fig
from trustworthy_grn.preprocessing import (
    basic_qc,
    detect_expression_state,
    ensure_raw_counts_layer,
    normalize_log1p,
)


def main() -> None:
    logger = setup_logger("03_preprocess")
    config = load_config()

    raw_path = resolve_path(config, "data", "raw", "kang_2018_original.h5ad")
    processed_path = resolve_path(config, "data", "processed", "kang_2018_processed.h5ad")
    fig_dir = resolve_path(config, "figures", "qc")

    logger.info("Loading raw dataset from %s", raw_path)
    adata = ad.read_h5ad(raw_path)
    logger.info("Input shape: %s", adata.shape)

    if None in adata.layers.keys():
        # anndata 0.13.2 quirk: `adata.layers[None] is adata.X` (the same object,
        # not a distinct stored layer) -- `del`ing it actually deletes X. This is
        # NOT a real extra layer, just how `.layers.keys()` enumerates here, so we
        # deliberately leave it untouched and only avoid formatting it as a string
        # elsewhere (see 02_audit_metadata.py).
        logger.info(
            "adata.layers reports a key=None entry that anndata 0.13.2 aliases directly to "
            "adata.X (verified: `adata.layers[None] is adata.X`); this is not a distinct "
            "stored layer and is left untouched."
        )

    expr_state = detect_expression_state(adata)
    adata = ensure_raw_counts_layer(adata, expr_state)

    adata = basic_qc(
        adata,
        min_genes_per_cell=config["qc"]["min_genes_per_cell"],
        min_cells_per_gene=config["qc"]["min_cells_per_gene"],
    )
    logger.info("Post-QC shape: %s", adata.shape)

    if "lognorm" not in adata.layers and expr_state["state"] != "log_transformed":
        adata = normalize_log1p(adata)
    elif expr_state["state"] == "log_transformed":
        adata.layers["lognorm"] = adata.X.copy()
        logger.info("adata.X already log-transformed; reused as layers['lognorm'] (no second transform applied).")

    audit = audit_obs(adata.obs)

    hist_figure(adata.obs["total_counts"], "Total counts per cell", "Total counts", fig_dir / "total_counts_hist")
    hist_figure(adata.obs["n_genes_by_counts"], "Detected genes per cell", "N genes", fig_dir / "n_genes_hist")
    if adata.obs["pct_counts_mt"].notna().any():
        hist_figure(adata.obs["pct_counts_mt"], "Mitochondrial percentage per cell", "% MT counts", fig_dir / "pct_mito_hist")
    else:
        logger.warning("pct_counts_mt is all-NaN; skipping mitochondrial QC figure.")

    if audit.donor_col:
        bar_counts_figure(adata.obs[audit.donor_col].value_counts(), "Cell counts by donor", "Donor", fig_dir / "cell_counts_by_donor")
    if audit.condition_col:
        bar_counts_figure(adata.obs[audit.condition_col].value_counts(), "Cell counts by condition", "Condition", fig_dir / "cell_counts_by_condition")
    if audit.celltype_col:
        bar_counts_figure(adata.obs[audit.celltype_col].value_counts(), "Cell counts by cell type", "Cell type", fig_dir / "cell_counts_by_celltype")

    logger.info("Computing PCA + neighbors + UMAP for visualization only (not used as edge evidence).")
    umap_source = adata.copy()
    umap_source.X = umap_source.layers["lognorm"]
    sc.pp.highly_variable_genes(umap_source, n_top_genes=min(2000, umap_source.n_vars - 1))
    sc.pp.pca(umap_source, n_comps=30, use_highly_variable=True)
    sc.pp.neighbors(umap_source)
    sc.tl.umap(umap_source)
    adata.obsm["X_umap"] = umap_source.obsm["X_umap"]
    adata.obsm["X_pca"] = umap_source.obsm["X_pca"]

    for color_key, label in [(audit.celltype_col, "celltype"), (audit.donor_col, "donor"), (audit.condition_col, "condition")]:
        if color_key is None:
            continue
        fig = sc.pl.umap(adata, color=color_key, title=f"UMAP colored by {label} (visualization only)", show=False, return_fig=True)
        save_fig(fig, fig_dir / f"umap_by_{label}")

    processed_path.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(processed_path)
    logger.info("Saved processed dataset to %s (shape=%s)", processed_path, adata.shape)

    log_run_footer(logger)


if __name__ == "__main__":
    main()
