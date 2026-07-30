"""Figure-generation helpers. Every figure is saved as both PNG and PDF."""

from __future__ import annotations

import logging
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)


def save_fig(fig: plt.Figure, out_stub: Path) -> None:
    """Save a figure as both <stub>.png and <stub>.pdf."""
    out_stub.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_stub.with_suffix(".png"), dpi=200, bbox_inches="tight")
    fig.savefig(out_stub.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)
    logger.info("Saved figure: %s.{png,pdf}", out_stub)


def hist_figure(values: pd.Series, title: str, xlabel: str, out_stub: Path, bins: int = 50) -> None:
    fig, ax = plt.subplots(figsize=(5, 4))
    ax.hist(values.dropna(), bins=bins, color="#4c72b0", edgecolor="white")
    ax.set_title(title)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("Number of cells")
    save_fig(fig, out_stub)


def bar_counts_figure(counts: pd.Series, title: str, xlabel: str, out_stub: Path) -> None:
    fig, ax = plt.subplots(figsize=(max(5, len(counts) * 0.5), 4))
    counts.sort_index().plot(kind="bar", ax=ax, color="#55a868")
    ax.set_title(title)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("Number of cells")
    plt.setp(ax.get_xticklabels(), rotation=45, ha="right")
    save_fig(fig, out_stub)


def heatmap_figure(table: pd.DataFrame, title: str, out_stub: Path) -> None:
    fig, ax = plt.subplots(figsize=(max(5, table.shape[1] * 0.6), max(4, table.shape[0] * 0.5)))
    im = ax.imshow(table.values, aspect="auto", cmap="viridis")
    ax.set_xticks(range(table.shape[1]))
    ax.set_xticklabels(table.columns, rotation=45, ha="right")
    ax.set_yticks(range(table.shape[0]))
    ax.set_yticklabels(table.index)
    ax.set_title(title)
    fig.colorbar(im, ax=ax, label="n_cells")
    save_fig(fig, out_stub)


def umap_figure(adata, color_key: str, title: str, out_stub: Path) -> None:
    """Plot a UMAP colored by ``color_key``. Visualization only; not evidence for edges."""
    import scanpy as sc

    fig = sc.pl.umap(adata, color=color_key, title=f"{title} (visualization only)", show=False, return_fig=True)
    save_fig(fig, out_stub)


def scatter_s_cell_vs_s_rep(stability: pd.DataFrame, out_stub: Path) -> None:
    fig, ax = plt.subplots(figsize=(5, 5))
    ax.scatter(stability["S_rep"], stability["S_cell"], s=6, alpha=0.35, color="#4c72b0")
    ax.plot([0, 1], [0, 1], "--", color="gray", label="S_cell = S_rep")
    high_delta = stability[stability["Delta"] >= 0.3]
    ax.scatter(
        high_delta["S_rep"], high_delta["S_cell"], s=10, color="#c44e52",
        label="high S_cell, low S_rep\n(pseudoreplication-sensitive / donor-fragile)",
    )
    ax.set_xlabel("S_rep (donor-aware selection frequency)")
    ax.set_ylabel("S_cell (cell-subsampling selection frequency)")
    ax.set_title("Cell-subsampling vs. donor-aware edge stability")
    ax.legend(loc="lower right", fontsize=7)
    save_fig(fig, out_stub)


def hist_delta(stability: pd.DataFrame, out_stub: Path) -> None:
    hist_figure(stability["Delta"], "Distribution of Delta = S_cell - S_rep", "Delta", out_stub, bins=40)


def scatter_s_algo_vs_s_cell(stability: pd.DataFrame, out_stub: Path) -> None:
    fig, ax = plt.subplots(figsize=(5, 5))
    ax.scatter(stability["S_algo"], stability["S_cell"], s=6, alpha=0.35, color="#55a868")
    ax.plot([0, 1], [0, 1], "--", color="gray")
    ax.set_xlabel("S_algo (algorithmic-seed selection frequency)")
    ax.set_ylabel("S_cell (cell-subsampling selection frequency)")
    ax.set_title("Algorithmic vs. cell-subsampling stability")
    save_fig(fig, out_stub)


def recurrent_edges_by_threshold(stability: pd.DataFrame, out_stub: Path) -> None:
    thresholds = np.linspace(0, 1, 21)
    fig, ax = plt.subplots(figsize=(6, 4))
    for col, label, color in [
        ("S_algo", "Algorithmic", "#4c72b0"),
        ("S_cell", "Cell-subsampling", "#55a868"),
        ("S_rep", "Donor-aware", "#c44e52"),
    ]:
        counts = [(stability[col] >= t).sum() for t in thresholds]
        ax.plot(thresholds, counts, label=label, color=color)
    ax.set_xlabel("Selection-frequency threshold")
    ax.set_ylabel("Number of recurrent edges")
    ax.set_title("Recurrent edges by stability threshold")
    ax.legend()
    save_fig(fig, out_stub)


def stability_scheme_boxplot(stability: pd.DataFrame, out_stub: Path) -> None:
    fig, ax = plt.subplots(figsize=(5, 4))
    data = [stability["S_algo"], stability["S_cell"], stability["S_rep"]]
    ax.boxplot(data, tick_labels=["S_algo", "S_cell", "S_rep"])
    ax.set_ylabel("Selection frequency")
    ax.set_title("Stability comparison across resampling schemes")
    save_fig(fig, out_stub)
