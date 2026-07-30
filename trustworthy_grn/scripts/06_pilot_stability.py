#!/usr/bin/env python
"""Pilot stability analysis: algorithmic, cell-subsampling, and donor-aware resampling.

Each individual run's top-k edge set is saved separately (restartable: runs
already on disk are skipped) before edge-level S_algo/S_cell/S_rep/Delta/T_stab
are computed and combined.

Outputs
-------
results/stability/algorithmic/run_*.parquet
results/stability/cell_subsampling/run_*.parquet
results/stability/donor_aware/run_*.parquet
results/stability/edge_stability.parquet
results/stability/edge_stability.csv.gz
tables/stability_summary.csv
tables/high_delta_edges.csv
tables/high_joint_stability_edges.csv
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import anndata as ad
import numpy as np
import pandas as pd

from trustworthy_grn.config import load_config, resolve_path
from trustworthy_grn.grn import (
    close_dask_client,
    make_local_dask_client,
    run_grnboost2,
    top_k_edges,
)
from trustworthy_grn.logging_utils import log_run_footer, setup_logger
from trustworthy_grn.metadata import audit_obs
from trustworthy_grn.sampling import (
    balanced_donor_sample,
    donor_subset,
    leave_one_donor_out_folds,
    pooled_cell_subsample,
    resolve_balanced_n,
)
from trustworthy_grn.stability import (
    combine_stability_scores,
    high_delta_edges,
    high_joint_stability_edges,
    selection_frequency,
)


def run_or_load(run_path: Path, expression, genes, tfs, seed, top_k, client, logger, run_label) -> pd.DataFrame:
    if run_path.exists():
        logger.info("Run already exists, skipping compute: %s", run_path)
        return pd.read_parquet(run_path)
    t0 = time.time()
    result, diagnostics = run_grnboost2(expression, genes, tfs, seed=seed, client=client)
    edges = top_k_edges(result, top_k)
    run_path.parent.mkdir(parents=True, exist_ok=True)
    edges.to_parquet(run_path, index=False)
    logger.info("%s: %s (%.1fs) -> %s", run_label, diagnostics, time.time() - t0, run_path)
    return edges


def main() -> None:
    logger = setup_logger("06_pilot_stability")
    config = load_config()

    balanced_path = resolve_path(config, "data", "processed", "primary_population_balanced.h5ad")
    unbalanced_path = resolve_path(config, "data", "processed", "primary_population_unbalanced.h5ad")
    balanced = ad.read_h5ad(balanced_path)
    unbalanced = ad.read_h5ad(unbalanced_path)
    audit = audit_obs(unbalanced.obs)
    donor_col = audit.donor_col

    selected_genes = pd.read_csv(resolve_path(config, "tables", "selected_genes.csv"))["gene"].tolist()
    genes = [g for g in selected_genes if g in balanced.var_names]
    measured_tfs = pd.read_csv(resolve_path(config, "tables", "measured_transcription_factors.csv"))["tf"].tolist()
    tfs = [t for t in measured_tfs if t in genes]
    top_k = config["top_k"]

    stability_dir = resolve_path(config, "results", "stability")
    n_workers = min(config["max_dask_workers"], max(1, (__import__("os").cpu_count() or 4) // 2))
    client, cluster = make_local_dask_client(n_workers=n_workers)

    def matrix_for(adata_subset) -> np.ndarray:
        sub = adata_subset[:, genes]
        X = sub.layers["lognorm"]
        if hasattr(X, "toarray"):
            X = X.toarray()
        return np.asarray(X, dtype=np.float64)

    try:
        # --- A. Algorithmic stability: same balanced matrix, different seeds ---
        algo_expr = matrix_for(balanced)
        algo_runs, algo_ids = [], []
        for seed in config["algorithmic_seeds"]:
            run_path = stability_dir / "algorithmic" / f"run_seed{seed}.parquet"
            edges = run_or_load(run_path, algo_expr, genes, tfs, seed, top_k, client, logger, "algorithmic")
            algo_runs.append(edges)
            algo_ids.append(f"algo_seed{seed}")

        # --- B. Cell-subsampling stability: donor-agnostic pooled 80% subsamples ---
        # Cells from all donors are pooled and sampled without regard to donor
        # identity (see trustworthy_grn.sampling.pooled_cell_subsample). This is
        # required for Delta = S_cell - S_rep to isolate the effect of respecting
        # donor identity during resampling (pseudoreplication sensitivity) --
        # donor-stratified subsampling (equal fraction forced per donor) would
        # not exercise that failure mode and was replaced after a correctness
        # review; see reports/run_summary.md for the full account.
        cell_runs, cell_ids = [], []
        retained_donors = balanced.obs[donor_col].unique().tolist()
        for i in range(config["cell_subsample_runs"]):
            seed = config["cell_subsample_seed_start"] + i
            run_path = stability_dir / "cell_subsampling" / f"run_{i:02d}_seed{seed}.parquet"
            if run_path.exists():
                cell_runs.append(pd.read_parquet(run_path))
                cell_ids.append(f"cell_{i:02d}")
                continue
            idx = pooled_cell_subsample(balanced.obs, config["cell_subsample_fraction"], seed)
            sub = balanced[idx]
            expr = matrix_for(sub)
            edges = run_or_load(run_path, expr, genes, tfs, seed, top_k, client, logger, f"cell_subsample_{i:02d}")
            cell_runs.append(edges)
            cell_ids.append(f"cell_{i:02d}")

        # --- C. Donor-aware stability: leave-one-donor-out + repeated donor subsets ---
        rep_runs, rep_ids = [], []

        if config["leave_one_donor_out"]:
            for held_out, retained in leave_one_donor_out_folds(retained_donors):
                run_path = stability_dir / "donor_aware" / f"loo_hold_{held_out}.parquet"
                if run_path.exists():
                    rep_runs.append(pd.read_parquet(run_path))
                    rep_ids.append(f"loo_{held_out}")
                    continue
                n_per_donor = resolve_balanced_n(
                    unbalanced.obs, donor_col, retained, config["max_cells_per_donor"], config["minimum_cells_per_donor"]
                )
                idx = balanced_donor_sample(
                    unbalanced.obs[unbalanced.obs[donor_col].isin(retained)], donor_col, n_per_donor, config["project_seed"]
                )
                sub = unbalanced[idx][:, genes]
                sub.layers["lognorm"] = sub.layers["lognorm"]
                expr = matrix_for(sub)
                seed = config["project_seed"]
                edges = run_or_load(run_path, expr, genes, tfs, seed, top_k, client, logger, f"loo_hold_{held_out}")
                rep_runs.append(edges)
                rep_ids.append(f"loo_{held_out}")
                logger.info("LOO fold holding out donor=%s used %d retained donors, n_per_donor=%d", held_out, len(retained), n_per_donor)

        n_donors_total = len(retained_donors)
        subset_size = config["donor_subset_size"]
        if subset_size >= n_donors_total:
            subset_size = max(2, int(round(0.75 * n_donors_total)))
            logger.warning("Configured donor_subset_size >= available donors; adapted to %d (75%% of %d).", subset_size, n_donors_total)

        for i in range(config["donor_subset_runs"]):
            seed = config["donor_subset_seed_start"] + i
            run_path = stability_dir / "donor_aware" / f"subset_{i:02d}_seed{seed}.parquet"
            if run_path.exists():
                rep_runs.append(pd.read_parquet(run_path))
                rep_ids.append(f"subset_{i:02d}")
                continue
            chosen_donors = donor_subset(retained_donors, subset_size, seed)
            n_per_donor = resolve_balanced_n(
                unbalanced.obs, donor_col, chosen_donors, config["max_cells_per_donor"], config["minimum_cells_per_donor"]
            )
            idx = balanced_donor_sample(
                unbalanced.obs[unbalanced.obs[donor_col].isin(chosen_donors)], donor_col, n_per_donor, seed
            )
            sub = unbalanced[idx][:, genes]
            expr = matrix_for(sub)
            edges = run_or_load(run_path, expr, genes, tfs, seed, top_k, client, logger, f"donor_subset_{i:02d}")
            rep_runs.append(edges)
            rep_ids.append(f"subset_{i:02d}")
    finally:
        close_dask_client(client, cluster)

    # --- combine at the configured top_k -------------------------------------------------
    algo_freq = selection_frequency(algo_runs, algo_ids)
    cell_freq = selection_frequency(cell_runs, cell_ids)
    rep_freq = selection_frequency(rep_runs, rep_ids)
    stability = combine_stability_scores(algo_freq, cell_freq, rep_freq)

    out_dir = resolve_path(config, "results", "stability")
    stability.to_parquet(out_dir / "edge_stability.parquet", index=False)
    stability.to_csv(out_dir / "edge_stability.csv.gz", index=False, compression="gzip")

    tables_dir = resolve_path(config, "tables")
    summary_rows = []
    for k in config["evaluation_k"]:
        if k > top_k:
            logger.warning("evaluation_k=%d exceeds pilot top_k=%d; skipping (would require re-running GRNBoost2).", k, top_k)
            continue
        algo_k = selection_frequency([top_k_edges(r, k) for r in algo_runs], algo_ids)
        cell_k = selection_frequency([top_k_edges(r, k) for r in cell_runs], cell_ids)
        rep_k = selection_frequency([top_k_edges(r, k) for r in rep_runs], rep_ids)
        stab_k = combine_stability_scores(algo_k, cell_k, rep_k)
        summary_rows.append(
            {
                "k": k,
                "n_edges_union": len(stab_k),
                "median_S_algo": stab_k["S_algo"].median(),
                "median_S_cell": stab_k["S_cell"].median(),
                "median_S_rep": stab_k["S_rep"].median(),
                "median_Delta": stab_k["Delta"].median(),
                "median_T_stab": stab_k["T_stab"].median(),
                "n_high_delta_edges_delta_ge_0.3": int((stab_k["Delta"] >= 0.3).sum()),
                "n_high_joint_stability_edges_tstab_ge_0.5": int((stab_k["T_stab"] >= 0.5).sum()),
            }
        )
    pd.DataFrame(summary_rows).to_csv(tables_dir / "stability_summary.csv", index=False)

    high_delta_edges(stability).to_csv(tables_dir / "high_delta_edges.csv", index=False)
    high_joint_stability_edges(stability).to_csv(tables_dir / "high_joint_stability_edges.csv", index=False)

    logger.info(
        "Stability analysis complete: %d algo runs, %d cell-subsample runs, %d donor-aware runs, %d unique edges evaluated.",
        len(algo_runs), len(cell_runs), len(rep_runs), len(stability),
    )
    log_run_footer(logger)


if __name__ == "__main__":
    main()
