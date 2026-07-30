#!/usr/bin/env python
"""Held-out, mechanism-based biological-recovery evaluation.

Tests whether stability-based edge selection (S_cell-ranked, S_rep-ranked,
T_stab-ranked) recovers more independent biological support than naive
GRNBoost2 importance ranking, at matched network size (k), above a
degree-preserving null. This is a SEPARATE downstream evaluation: it never
feeds back into S_algo/S_cell/S_rep/Delta/T_stab, and edge-reference
comparisons ignore GRNBoost2's unsigned importance and CollecTRI/KnockTF's
signed direction alike -- everything is compared on (TF, target) pair
membership only.

Primary reference: CollecTRI (literature-curated, mechanism-supported).
Secondary reference: KnockTF (TF perturbation differential expression,
downloaded via a public Harmonizome mirror) -- attempted because it is
feasible in this environment; if the download fails at run time, this is
logged and the secondary analysis is skipped without failing the run.

Outputs
-------
data/external/collectri_human.csv, data/manifests/collectri_manifest.json
data/external/knocktf_edges.csv, data/manifests/knocktf_manifest.json (if feasible)
results/evaluation/edge_support.parquet
tables/selection_comparison.csv
tables/enrichment_null_summary.csv
figures/evaluation/precision_vs_k.{png,pdf}
(+ *_knocktf_supplementary variants of the table/figure outputs above, if feasible)
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from trustworthy_grn.config import load_config, resolve_path
from trustworthy_grn.evaluation import (
    build_candidate_adjacency,
    build_reference_network,
    degree_preserving_null,
    download_collectri,
    download_knocktf,
    empirical_p_value,
    precision_on_evaluable,
    tag_edge_support,
)
from trustworthy_grn.io import atomic_write_json, sha256_file
from trustworthy_grn.logging_utils import log_run_footer, setup_logger
from trustworthy_grn.plotting import save_fig

STRATEGY_SCORE_COL = {
    "naive_importance": "importance",
    "s_cell": "S_cell",
    "s_rep": "S_rep",
    "t_stab": "T_stab",
}
STRATEGY_LABEL = {
    "naive_importance": "Naive GRNBoost2 importance",
    "s_cell": "S_cell-ranked",
    "s_rep": "S_rep-ranked",
    "t_stab": "T_stab-ranked",
}
STRATEGY_COLOR = {
    "naive_importance": "#4c72b0",
    "s_cell": "#55a868",
    "s_rep": "#c44e52",
    "t_stab": "#8172b2",
}


def load_or_download_collectri(config, logger) -> pd.DataFrame:
    path = resolve_path(config, "data", "external", "collectri_human.csv")
    manifest_path = resolve_path(config, "data", "manifests", "collectri_manifest.json")
    if path.exists():
        logger.info("Loading cached CollecTRI network: %s", path)
        return pd.read_csv(path)

    organism = config["held_out_evaluation"]["collectri_organism"]
    df = download_collectri(organism=organism)
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, index=False)
    manifest = {
        "source": "decoupler.op.collectri (OmniPath-backed)",
        "organism": organism,
        "download_date": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "n_interactions": len(df),
        "n_tfs": int(df["source"].nunique()),
        "n_targets": int(df["target"].nunique()),
        "saved_path": str(path),
        "sha256": sha256_file(path),
        "license": "academic",
        "used_for": "held-out, exploratory biological-recovery evaluation (not used to design or tune S_algo/S_cell/S_rep/T_stab)",
    }
    atomic_write_json(manifest_path, manifest)
    logger.info("Downloaded and cached CollecTRI: %s", manifest)
    return df


def load_or_download_knocktf(config, logger) -> pd.DataFrame | None:
    hoe = config["held_out_evaluation"]
    if not hoe.get("knocktf_enabled", False):
        logger.info("KnockTF disabled in config; skipping secondary reference.")
        return None

    path = resolve_path(config, "data", "external", "knocktf_edges.csv")
    manifest_path = resolve_path(config, "data", "manifests", "knocktf_manifest.json")
    if path.exists():
        logger.info("Loading cached KnockTF network: %s", path)
        return pd.read_csv(path)

    df = download_knocktf(url=hoe["knocktf_url"])
    if df is None:
        logger.warning(
            "KnockTF download/parse failed at run time (feasibility check passed in an earlier "
            "interactive session, but this is a fresh network call) -- proceeding with CollecTRI "
            "only, per protocol's 'if feasible' allowance for the secondary reference."
        )
        return None

    path.parent.mkdir(parents=True, exist_ok=True)
    keep_cols = [c for c in ["tf_symbol", "Gene", "FC", "Log2FC", "threshold"] if c in df.columns]
    df[keep_cols].to_csv(path, index=False)
    manifest = {
        "source": "Harmonizome bulk mirror of KnockTF (TF knockdown/knockout differential expression)",
        "url": hoe["knocktf_url"],
        "download_date": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "n_raw_rows": len(df),
        "n_unique_pairs": int(df[["tf_symbol", "Gene"]].drop_duplicates().shape[0]),
        "n_tfs": int(df["tf_symbol"].nunique()),
        "n_genes": int(df["Gene"].nunique()),
        "saved_path": str(path),
        "sha256": sha256_file(path),
        "used_for": "held-out, exploratory biological-recovery evaluation (secondary, orthogonal to CollecTRI)",
        "caveat": (
            "Perturbational (knockdown/knockout) differential expression evidence captures both "
            "direct and indirect regulatory effects, unlike CollecTRI's literature-curated "
            "(largely direct) interactions -- it is 'orthogonal' in evidence type, not a stricter "
            "or weaker version of the same claim."
        ),
    }
    atomic_write_json(manifest_path, manifest)
    logger.info("Downloaded and cached KnockTF: %s", manifest)
    return df


def edge_key(tf: pd.Series, target: pd.Series) -> pd.Series:
    return tf.astype(str) + "->" + target.astype(str)


def rank_edges(
    df: pd.DataFrame, score_col: str, baseline_importance: dict, max_k: int
) -> pd.DataFrame:
    """Rank edges by ``score_col`` desc, tie-broken by baseline importance desc, then edge key.

    Baseline GRNBoost2 importance is defined for every candidate (TF, target)
    pair (the fixed feature/TF universe is identical across every pilot run),
    so it is always available as a deterministic tie-break -- this matters
    most for strategies with few distinct score values (S_cell/S_rep/T_stab
    take at most a handful of values, e.g. 0, 1/28, 2/28, ..., 1).
    """
    d = df.copy()
    d["_edge_key"] = edge_key(d["TF"], d["target"])
    d["_baseline_importance"] = [
        baseline_importance.get((tf, tgt), -1.0) for tf, tgt in zip(d["TF"].astype(str), d["target"].astype(str))
    ]
    d = d.sort_values([score_col, "_baseline_importance", "_edge_key"], ascending=[False, False, True])
    return d.head(max_k)[["TF", "target", score_col]].reset_index(drop=True)


def main() -> None:
    logger = setup_logger("09_held_out_evaluation")
    config = load_config()
    hoe = config["held_out_evaluation"]
    rng_seed_start = hoe["null_seed_start"]

    baseline = pd.read_parquet(resolve_path(config, "results", "baseline", "grnboost2_baseline.parquet"))
    stability = pd.read_parquet(resolve_path(config, "results", "stability", "edge_stability.parquet"))
    logger.info("Loaded baseline (%d edges) and stability table (%d unique edges).", len(baseline), len(stability))

    baseline_importance = {
        (tf, tgt): imp for tf, tgt, imp in zip(baseline["TF"].astype(str), baseline["target"].astype(str), baseline["importance"])
    }
    candidate_pairs = set(baseline_importance.keys())
    candidate_adjacency = build_candidate_adjacency(candidate_pairs)
    logger.info("Baseline candidate universe: %d (TF, target) pairs.", len(candidate_pairs))

    evaluation_k = hoe["evaluation_k"]
    max_k = max(evaluation_k)
    strategies = hoe["strategies"]

    ranked_full = {}
    for strategy in strategies:
        score_col = STRATEGY_SCORE_COL[strategy]
        source_df = baseline if strategy == "naive_importance" else stability
        ranked_full[strategy] = rank_edges(source_df, score_col, baseline_importance, max_k)
        n_nonzero = int((ranked_full[strategy][score_col] > 0).sum()) if score_col != "importance" else max_k
        logger.info(
            "Strategy '%s' ranked (top %d): %d/%d edges have a nonzero '%s' score (rest tie-broken by baseline importance).",
            strategy, max_k, n_nonzero, max_k, score_col,
        )

    # --- references -----------------------------------------------------------------
    collectri_df = load_or_download_collectri(config, logger)
    collectri_ref = build_reference_network(
        collectri_df, "source", "target", "collectri", "CollecTRI (literature-curated, mechanism-supported)"
    )
    references = [collectri_ref]

    knocktf_df = load_or_download_knocktf(config, logger)
    knocktf_ref = None
    if knocktf_df is not None:
        knocktf_ref = build_reference_network(
            knocktf_df, "tf_symbol", "Gene", "knocktf", "KnockTF (TF knockdown/knockout differential expression, via Harmonizome)"
        )
        references.append(knocktf_ref)
    else:
        logger.warning("KnockTF unavailable -- proceeding with CollecTRI as the sole reference (protocol allows this).")

    # --- edge_support.parquet: tag the union of every strategy's top-max_k edges -----
    union_edges = (
        pd.concat([ranked_full[s][["TF", "target"]] for s in strategies], ignore_index=True)
        .drop_duplicates()
        .reset_index(drop=True)
    )
    edge_support = union_edges.copy()
    edge_support["baseline_importance"] = [
        baseline_importance.get((tf, tgt), np.nan) for tf, tgt in zip(edge_support["TF"], edge_support["target"])
    ]
    stab_lookup = stability.set_index(["TF", "target"])[["S_algo", "S_cell", "S_rep", "T_stab", "Delta"]]
    stab_joined = stab_lookup.reindex(pd.MultiIndex.from_frame(edge_support[["TF", "target"]]))
    for col in ["S_algo", "S_cell", "S_rep", "T_stab", "Delta"]:
        edge_support[col] = stab_joined[col].to_numpy()
    for ref in references:
        edge_support[f"{ref.name}_status"] = tag_edge_support(edge_support, ref).to_numpy()

    evaluation_dir = resolve_path(config, "results", "evaluation")
    evaluation_dir.mkdir(parents=True, exist_ok=True)
    edge_support.to_parquet(evaluation_dir / "edge_support.parquet", index=False)
    logger.info("Saved edge_support.parquet: %d unique edges tagged against %d reference(s).", len(edge_support), len(references))

    # --- selection comparison + degree-preserving null enrichment --------------------
    n_null = hoe["n_null_pilot"]
    swap_multiplier = hoe["swap_multiplier"]
    max_attempt_multiplier = hoe["max_attempt_multiplier"]

    comparison_rows = []
    null_summary_rows = []
    seed_counter = 0
    t_start = time.time()

    for strategy in strategies:
        score_col = STRATEGY_SCORE_COL[strategy]
        for k in evaluation_k:
            selected = ranked_full[strategy].head(k)
            edge_pairs = list(zip(selected["TF"].astype(str), selected["target"].astype(str)))

            null_precisions = {ref.name: [] for ref in references}
            swap_fractions = []
            for _ in range(n_null):
                seed = rng_seed_start + seed_counter
                seed_counter += 1
                null_edges, diag = degree_preserving_null(
                    edge_pairs, candidate_pairs, candidate_adjacency, seed=seed,
                    swap_multiplier=swap_multiplier, max_attempt_multiplier=max_attempt_multiplier,
                )
                swap_fractions.append(diag["successful_swaps"] / diag["target_swaps"] if diag["target_swaps"] else 1.0)
                null_df = pd.DataFrame(null_edges, columns=["TF", "target"])
                for ref in references:
                    null_status = tag_edge_support(null_df, ref)
                    null_precisions[ref.name].append(precision_on_evaluable(null_status)["precision"])

            for ref in references:
                observed_status = tag_edge_support(selected, ref)
                obs_stats = precision_on_evaluable(observed_status)
                comparison_rows.append(
                    {"reference": ref.name, "strategy": strategy, "strategy_label": STRATEGY_LABEL[strategy], "k": k, **obs_stats}
                )

                null_arr = np.array(null_precisions[ref.name], dtype=float)
                null_arr_valid = null_arr[~np.isnan(null_arr)]
                null_median = float(np.median(null_arr_valid)) if len(null_arr_valid) else float("nan")
                enrichment = (
                    obs_stats["precision"] / null_median
                    if null_median not in (0, float("nan")) and not np.isnan(null_median)
                    else float("nan")
                )
                null_summary_rows.append(
                    {
                        "reference": ref.name,
                        "strategy": strategy,
                        "k": k,
                        "n_null": len(null_arr_valid),
                        "null_mean_precision": float(np.mean(null_arr_valid)) if len(null_arr_valid) else float("nan"),
                        "null_median_precision": null_median,
                        "null_std_precision": float(np.std(null_arr_valid)) if len(null_arr_valid) else float("nan"),
                        "null_p2_5": float(np.percentile(null_arr_valid, 2.5)) if len(null_arr_valid) else float("nan"),
                        "null_p97_5": float(np.percentile(null_arr_valid, 97.5)) if len(null_arr_valid) else float("nan"),
                        "observed_precision": obs_stats["precision"],
                        "enrichment_vs_null_median": enrichment,
                        "empirical_p_value": empirical_p_value(obs_stats["precision"], null_arr_valid),
                        "mean_swap_success_fraction": float(np.mean(swap_fractions)),
                    }
                )
            logger.info(
                "strategy=%s k=%d: observed_collectri_precision=%.3f null_median=%.3f (%.1fs elapsed total)",
                strategy, k, comparison_rows[-len(references)]["precision"],
                null_summary_rows[-len(references)]["null_median_precision"], time.time() - t_start,
            )

    comparison_df = pd.DataFrame(comparison_rows)
    null_summary_df = pd.DataFrame(null_summary_rows)

    tables_dir = resolve_path(config, "tables")
    collectri_comparison = comparison_df[comparison_df["reference"] == "collectri"].drop(columns=["reference"])
    collectri_null = null_summary_df[null_summary_df["reference"] == "collectri"].drop(columns=["reference"])
    collectri_comparison.to_csv(tables_dir / "selection_comparison.csv", index=False)
    collectri_null.to_csv(tables_dir / "enrichment_null_summary.csv", index=False)

    if knocktf_ref is not None:
        knocktf_comparison = comparison_df[comparison_df["reference"] == "knocktf"].drop(columns=["reference"])
        knocktf_null = null_summary_df[null_summary_df["reference"] == "knocktf"].drop(columns=["reference"])
        knocktf_comparison.to_csv(tables_dir / "selection_comparison_knocktf_supplementary.csv", index=False)
        knocktf_null.to_csv(tables_dir / "enrichment_null_summary_knocktf_supplementary.csv", index=False)

    # --- figure: precision vs k, 4 strategies + null band -----------------------------
    def make_precision_figure(comparison_sub: pd.DataFrame, null_sub: pd.DataFrame, out_stub: Path, ref_label: str) -> None:
        fig, ax = plt.subplots(figsize=(6.5, 5))
        for strategy in strategies:
            c = comparison_sub[comparison_sub["strategy"] == strategy].sort_values("k")
            n = null_sub[null_sub["strategy"] == strategy].sort_values("k")
            color = STRATEGY_COLOR[strategy]
            ax.plot(c["k"], c["precision"], marker="o", color=color, label=STRATEGY_LABEL[strategy])
            ax.fill_between(n["k"], n["null_p2_5"], n["null_p97_5"], color=color, alpha=0.12)
            ax.plot(n["k"], n["null_median_precision"], linestyle="--", color=color, alpha=0.5, linewidth=1)
        ax.set_xlabel("k (selected network size)")
        ax.set_ylabel(f"Precision = supported / evaluable ({ref_label})")
        ax.set_title(f"Held-out biological recovery vs. selection strategy ({ref_label})\nshaded = degree-preserving null 95% band, dashed = null median")
        ax.legend(fontsize=8, loc="best")
        save_fig(fig, out_stub)

    figures_dir = resolve_path(config, "figures", "evaluation")
    make_precision_figure(collectri_comparison, collectri_null, figures_dir / "precision_vs_k", "CollecTRI")
    if knocktf_ref is not None:
        make_precision_figure(
            knocktf_comparison, knocktf_null, figures_dir / "precision_vs_k_knocktf_supplementary", "KnockTF (supplementary)"
        )

    # --- interpretation guardrail logging (descriptive, not formal inference) --------
    tstab_vs_naive = collectri_comparison[collectri_comparison["strategy"].isin(["t_stab", "naive_importance"])]
    logger.info("T_stab vs naive_importance precision by k (CollecTRI, descriptive only, n=8 donors, overlapping LODO folds):\n%s",
                tstab_vs_naive.pivot(index="k", columns="strategy", values="precision").to_string())

    log_run_footer(logger)


if __name__ == "__main__":
    main()
