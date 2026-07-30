"""Edge-level stability scoring across resampling schemes.

Definitions (see reports/methodological_research.md for justification):
  S_algo(e)  -- selection frequency across identical-data, different-seed runs.
  S_cell(e)  -- selection frequency across donor-agnostic pooled random cell-subsample runs.
  S_rep(e)   -- selection frequency across donor-aware runs (leave-one-out + donor subsets).
  Delta(e)   = S_cell(e) - S_rep(e)
  T_stab(e)  = min(S_cell(e), S_rep(e))

"Selection" means the edge appears in a run's fixed-size top-k edge set.
"""

from __future__ import annotations

import logging

import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)


def _edge_frame(df: pd.DataFrame, run_id: str) -> pd.DataFrame:
    out = df[["TF", "target", "importance"]].copy()
    out["edge"] = out["TF"].astype(str) + "->" + out["target"].astype(str)
    out["rank"] = np.arange(1, len(out) + 1)
    out["run_id"] = run_id
    return out


def selection_frequency(run_frames: list[pd.DataFrame], run_ids: list[str]) -> pd.DataFrame:
    """Compute per-edge selection frequency, median importance/rank, and rank dispersion.

    Parameters
    ----------
    run_frames:
        One top-k edge DataFrame (columns TF, target, importance) per run.
    run_ids:
        Identifier for each run, same length as ``run_frames``.

    Returns
    -------
    DataFrame indexed by edge with columns: selection_frequency, n_runs_evaluable,
    median_importance, median_rank, rank_dispersion (IQR of rank among runs
    where the edge appears).
    """
    if len(run_frames) != len(run_ids):
        raise ValueError("run_frames and run_ids must have the same length")
    n_runs = len(run_frames)
    if n_runs == 0:
        return pd.DataFrame(
            columns=["selection_frequency", "n_runs_evaluable", "median_importance", "median_rank", "rank_dispersion"]
        )

    combined = pd.concat(
        [_edge_frame(df, rid) for df, rid in zip(run_frames, run_ids)], ignore_index=True
    )
    grouped = combined.groupby("edge")
    summary = grouped.agg(
        n_runs_present=("run_id", "nunique"),
        median_importance=("importance", "median"),
        median_rank=("rank", "median"),
        rank_q1=("rank", lambda s: s.quantile(0.25)),
        rank_q3=("rank", lambda s: s.quantile(0.75)),
    )
    summary["selection_frequency"] = summary["n_runs_present"] / n_runs
    summary["rank_dispersion"] = summary["rank_q3"] - summary["rank_q1"]
    summary["n_runs_evaluable"] = n_runs
    return summary[
        ["selection_frequency", "n_runs_evaluable", "median_importance", "median_rank", "rank_dispersion"]
    ]


def combine_stability_scores(
    algo: pd.DataFrame, cell: pd.DataFrame, rep: pd.DataFrame
) -> pd.DataFrame:
    """Join per-scheme selection-frequency tables into one edge-stability table.

    Produces S_algo, S_cell, S_rep, Delta = S_cell - S_rep, T_stab = min(S_cell, S_rep).
    Edges absent from a scheme's candidate universe get a score of 0 for that
    scheme (they were never selected) provided they were evaluable in at
    least one scheme; this is recorded via the ``*_n_runs`` columns.
    """
    all_edges = sorted(set(algo.index) | set(cell.index) | set(rep.index))
    out = pd.DataFrame(index=all_edges)
    out.index.name = "edge"

    for name, df in [("algo", algo), ("cell", cell), ("rep", rep)]:
        s = df["selection_frequency"].reindex(all_edges).fillna(0.0)
        out[f"S_{name}"] = s
        out[f"{name}_median_importance"] = df["median_importance"].reindex(all_edges)
        out[f"{name}_median_rank"] = df["median_rank"].reindex(all_edges)
        out[f"{name}_rank_dispersion"] = df["rank_dispersion"].reindex(all_edges)
        out[f"{name}_n_runs"] = df["n_runs_evaluable"].reindex(all_edges).fillna(0).astype(int)

    out["Delta"] = out["S_cell"] - out["S_rep"]
    out["T_stab"] = out[["S_cell", "S_rep"]].min(axis=1)

    tf_target = out.index.to_series().str.split("->", n=1, expand=True)
    out["TF"] = tf_target[0]
    out["target"] = tf_target[1]

    logger.info(
        "Combined stability table: %d unique edges across algo/cell/rep schemes", len(out)
    )
    return out.reset_index(drop=True)


def high_delta_edges(stability: pd.DataFrame, delta_threshold: float = 0.3) -> pd.DataFrame:
    """Edges with high S_cell but comparatively low S_rep (pseudoreplication-sensitive)."""
    return (
        stability[stability["Delta"] >= delta_threshold]
        .sort_values("Delta", ascending=False)
        .copy()
    )


def high_joint_stability_edges(stability: pd.DataFrame, t_stab_threshold: float = 0.5) -> pd.DataFrame:
    """Edges that are stable under both cell-subsampling and donor-aware resampling."""
    return (
        stability[stability["T_stab"] >= t_stab_threshold]
        .sort_values("T_stab", ascending=False)
        .copy()
    )
