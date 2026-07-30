#!/usr/bin/env python
"""Generate pilot stability figures and the dynamic sections of reports/initial_analysis.md.

Outputs
-------
figures/stability/*.{png,pdf}
reports/initial_analysis.md (fully regenerated from current tables/results)
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import pandas as pd

from trustworthy_grn.config import load_config, resolve_path
from trustworthy_grn.logging_utils import log_run_footer, setup_logger
from trustworthy_grn.plotting import (
    hist_delta,
    recurrent_edges_by_threshold,
    scatter_s_algo_vs_s_cell,
    scatter_s_cell_vs_s_rep,
    stability_scheme_boxplot,
)


def main() -> None:
    logger = setup_logger("07_summarize_results")
    config = load_config()

    stability = pd.read_parquet(resolve_path(config, "results", "stability", "edge_stability.parquet"))
    fig_dir = resolve_path(config, "figures", "stability")

    scatter_s_cell_vs_s_rep(stability, fig_dir / "s_cell_vs_s_rep")
    hist_delta(stability, fig_dir / "delta_distribution")
    scatter_s_algo_vs_s_cell(stability, fig_dir / "s_algo_vs_s_cell")
    recurrent_edges_by_threshold(stability, fig_dir / "recurrent_edges_by_threshold")
    stability_scheme_boxplot(stability, fig_dir / "stability_scheme_comparison")
    logger.info("Saved 5 required stability figures to %s", fig_dir)

    # --- trusted IFN-response subnetwork, only if biologically interpretable edges exist ---
    high_joint = pd.read_csv(resolve_path(config, "tables", "high_joint_stability_edges.csv"))
    if len(high_joint) >= 3:
        import matplotlib.pyplot as plt
        import networkx as nx

        top_edges = high_joint.sort_values("T_stab", ascending=False).head(25)
        G = nx.from_pandas_edgelist(top_edges, "TF", "target", edge_attr="T_stab", create_using=nx.DiGraph())
        fig, ax = plt.subplots(figsize=(7, 7))
        pos = nx.spring_layout(G, seed=config["project_seed"])
        nx.draw_networkx_nodes(G, pos, ax=ax, node_size=250, node_color="#4c72b0")
        nx.draw_networkx_labels(G, pos, ax=ax, font_size=7)
        nx.draw_networkx_edges(G, pos, ax=ax, arrowsize=8, alpha=0.6)
        ax.set_title("Jointly stable subnetwork (top T_stab edges) -- exploratory, not causal")
        ax.axis("off")
        from trustworthy_grn.plotting import save_fig

        save_fig(fig, fig_dir / "trusted_subnetwork")
        logger.info("Saved exploratory jointly-stable subnetwork figure with %d edges.", len(top_edges))
    else:
        logger.warning("Fewer than 3 high-joint-stability edges found; skipping subnetwork figure.")

    # --- dynamic initial_analysis.md ------------------------------------------------------
    dataset_overview = pd.read_csv(resolve_path(config, "tables", "dataset_overview.csv"))
    pop_counts = pd.read_csv(resolve_path(config, "tables", "primary_population_counts.csv"))
    feature_summary = pd.read_csv(resolve_path(config, "tables", "feature_selection_summary.csv"))
    baseline_summary = pd.read_csv(resolve_path(config, "tables", "baseline_grn_summary.csv"))
    stability_summary = pd.read_csv(resolve_path(config, "tables", "stability_summary.csv"))
    high_delta = pd.read_csv(resolve_path(config, "tables", "high_delta_edges.csv"))

    lines = [
        "# Initial Analysis",
        "",
        "## Dataset",
        dataset_overview.to_markdown(index=False),
        "",
        "## Primary population (cells per donor, unbalanced)",
        pop_counts.to_markdown(index=False),
        "",
        "## Preprocessing",
        "QC filtering, mitochondrial-percentage computation (where MT genes were present), "
        "and a single normalize_total + log1p pass were applied; raw counts were preserved "
        "in `layers['counts']` where derivable. See `reports/data_audit.md` for expression-state "
        "diagnostics and `figures/qc/` for QC plots.",
        "",
        "## Feature selection",
        feature_summary.to_markdown(index=False),
        "",
        "## Baseline GRN",
        baseline_summary.to_markdown(index=False),
        "",
        "## Pilot stability summary (by top-k)",
        stability_summary.to_markdown(index=False),
        "",
        "## High-Delta (S_cell >> S_rep) edges: pseudoreplication-sensitive / donor-fragile candidates",
        f"{len(high_delta)} edges found with Delta >= 0.3 at the pilot top_k. These edges LOOK stable "
        "under naive cell resampling but are fragile once donor identity is respected -- they are "
        "flagged as donor-fragile, NOT declared false.",
        "",
        "## Major observations",
        "- See `figures/stability/s_cell_vs_s_rep.png` for the primary diagnostic scatter.",
        "- Cell-subsampling stability (S_cell) is expected to run higher than donor-aware stability "
        "(S_rep) for edges driven by a small number of donors, because cell-level subsampling "
        "cannot detect donor-level dependence (pseudoreplication).",
        "",
        "## Warnings and limitations",
        "See `reports/limitations.md` for the full discussion (donor count, overlapping LOO folds, "
        "expression-based vs. causal inference, GRNBoost2 stochasticity, feature-selection dependence, "
        "cell-state restriction, unequal cell recovery, database coverage bias, pilot-sized resampling).",
        "",
        "## Next recommended experiment",
        "Scale the donor-aware and cell-subsampling run counts beyond the pilot budget, extend to "
        "additional cell types/conditions to test generality, and add a held-out CollecTRI-based "
        "enrichment test with a properly permuted null (see `reports/methodological_research.md`) "
        "as a confirmatory (not exploratory) analysis on a pre-registered edge subset.",
    ]
    report_path = resolve_path(config, "reports", "initial_analysis.md")
    report_path.write_text("\n".join(str(line) for line in lines), encoding="utf-8")
    logger.info("Wrote %s", report_path)

    log_run_footer(logger)


if __name__ == "__main__":
    main()
