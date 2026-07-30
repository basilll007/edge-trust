#!/usr/bin/env python
"""Run the baseline GRNBoost2 network on the balanced primary population.

Outputs
-------
results/baseline/grnboost2_baseline.parquet
results/baseline/grnboost2_baseline.csv.gz
tables/baseline_grn_summary.csv
figures/baseline/top_tf_outdegree.{png,pdf}
figures/baseline/importance_distribution.{png,pdf}
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import anndata as ad
import numpy as np
import pandas as pd

from trustworthy_grn.config import load_config, resolve_path
from trustworthy_grn.grn import close_dask_client, make_local_dask_client, run_grnboost2
from trustworthy_grn.logging_utils import log_run_footer, setup_logger
from trustworthy_grn.plotting import hist_figure, save_fig


def load_feature_matrix(config) -> tuple[np.ndarray, list[str], list[str]]:
    balanced_path = resolve_path(config, "data", "processed", "primary_population_balanced.h5ad")
    adata = ad.read_h5ad(balanced_path)
    selected_genes = pd.read_csv(resolve_path(config, "tables", "selected_genes.csv"))
    measured_tfs = pd.read_csv(resolve_path(config, "tables", "measured_transcription_factors.csv"))["tf"].tolist()

    genes = [g for g in selected_genes["gene"] if g in adata.var_names]
    sub = adata[:, genes]
    X = sub.layers["lognorm"]
    if hasattr(X, "toarray"):
        X = X.toarray()
    tfs = [t for t in measured_tfs if t in genes]
    return np.asarray(X, dtype=np.float64), genes, tfs


def main() -> None:
    logger = setup_logger("05_baseline_grn")
    config = load_config()
    seed = config["grnboost2_seed"]

    expression, genes, tfs = load_feature_matrix(config)
    logger.info("Baseline GRN input: %d cells x %d genes, %d TFs, seed=%d", expression.shape[0], expression.shape[1], len(tfs), seed)

    import os

    n_workers = min(config["max_dask_workers"], max(1, (os.cpu_count() or 4) // 2))
    client, cluster = make_local_dask_client(n_workers=n_workers)
    try:
        result, diagnostics = run_grnboost2(expression, genes, tfs, seed=seed, client=client)
    finally:
        close_dask_client(client, cluster)

    logger.info("Baseline GRN diagnostics: %s", diagnostics)

    out_dir = resolve_path(config, "results", "baseline")
    out_dir.mkdir(parents=True, exist_ok=True)
    result.to_parquet(out_dir / "grnboost2_baseline.parquet", index=False)
    result.to_csv(out_dir / "grnboost2_baseline.csv.gz", index=False, compression="gzip")
    logger.info("Saved %d baseline edges.", len(result))

    summary = pd.DataFrame(
        [
            {
                "n_cells": diagnostics.n_cells,
                "n_genes": diagnostics.n_genes,
                "n_tfs": diagnostics.n_tfs,
                "n_edges_raw": diagnostics.n_edges_raw,
                "n_edges_after_selfloop_removal": diagnostics.n_edges_after_selfloop_removal,
                "runtime_seconds": diagnostics.runtime_seconds,
                "seed": diagnostics.seed,
                "n_workers": n_workers,
            }
        ]
    )
    summary.to_csv(resolve_path(config, "tables", "baseline_grn_summary.csv"), index=False)

    fig_dir = resolve_path(config, "figures", "baseline")
    top_out = result.groupby("TF")["target"].count().sort_values(ascending=False).head(20)
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(6, 5))
    top_out.sort_values().plot(kind="barh", ax=ax, color="#4c72b0")
    ax.set_xlabel("Out-degree (number of predicted targets)")
    ax.set_title("Top 20 TFs by out-degree (baseline GRN)")
    save_fig(fig, fig_dir / "top_tf_outdegree")

    hist_figure(result["importance"], "GRNBoost2 importance distribution (baseline)", "Importance (unsigned, not a causal effect size)", fig_dir / "importance_distribution")

    log_run_footer(logger)


if __name__ == "__main__":
    main()
