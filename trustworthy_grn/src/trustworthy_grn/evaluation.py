"""Held-out, mechanism-based biological support for candidate GRN edges.

Two independent reference sources are supported:

  * CollecTRI (primary) -- literature-curated, mechanism-supported TF-target
    interactions (:func:`download_collectri`), accessed via `decoupler.op.collectri`.
  * KnockTF (secondary, "if feasible") -- TF knockdown/knockout differential
    expression evidence (:func:`download_knocktf`), accessed via a public
    Harmonizome bulk-download mirror. This is functional/perturbational
    evidence rather than literature curation, so it is a genuinely orthogonal
    check on CollecTRI, at the cost of also capturing indirect/downstream
    (non-physical) regulatory effects.

Per the study protocol this module is NOT part of the pilot stability score
(T_stab = min(S_cell, S_rep) only) and never folds reference evidence into
S_algo/S_cell/S_rep/Delta/T_stab. GRNBoost2 importance is unsigned and is
never used here to infer activation/repression; edges are compared to
references on (TF, target) pair membership only, ignoring interaction sign.

Absence of an edge from a reference is NOT evidence the edge is false --
databases have incomplete, literature-biased, and cell-type-biased coverage
(see reports/methodological_research.md, item 8). "Contradicted" here means
something narrower and weaker than "false": the reference has *directional*
evidence only for the reverse pair (target -> TF), never that the forward
edge itself was tested and refuted.
"""

from __future__ import annotations

import gzip
import io
import logging
from dataclasses import dataclass

import numpy as np
import pandas as pd
import requests

logger = logging.getLogger(__name__)

DEFAULT_KNOCKTF_URL = "https://maayanlab.cloud/static/hdfs/harmonizome/data/knocktf/gene_attribute_edges.txt.gz"

SUPPORT_CATEGORIES = ("supported", "contradicted", "not_found_in_reference", "unevaluable")


@dataclass
class ReferenceNetwork:
    """A held-out reference network reduced to what tagging needs."""

    name: str
    pairs: set[tuple[str, str]]  # directed (regulator, target) pairs
    genes: set[str]  # full gene vocabulary covered by the reference
    n_raw_rows: int
    source_description: str


def download_collectri(organism: str = "human") -> pd.DataFrame:
    """Download the CollecTRI regulatory network via decoupler.

    Returns the raw long-format DataFrame (columns include at least
    'source', 'target', 'weight'); raises on failure rather than silently
    returning an empty/fabricated table.
    """
    import decoupler as dc

    df = dc.op.collectri(organism=organism)
    if df is None or len(df) == 0:
        raise RuntimeError("decoupler.op.collectri returned an empty result.")
    logger.info("Downloaded CollecTRI (%s): %d interactions, %d TFs, %d targets",
                organism, len(df), df["source"].nunique(), df["target"].nunique())
    return df


def download_knocktf(url: str = DEFAULT_KNOCKTF_URL, timeout: int = 60) -> pd.DataFrame | None:
    """Download and parse the KnockTF (via Harmonizome) TF-perturbation edge list.

    Returns ``None`` (never fabricated data) if the download or parsing
    fails for any reason -- KnockTF is an optional, "if feasible" secondary
    reference per the study protocol, so callers must handle ``None``
    gracefully and document its absence rather than treating it as an error.

    The raw file's 'TF' column holds a per-experiment perturbation ID of the
    form ``"<GENE_SYMBOL>_<dataset>_<id>"`` (e.g. ``"AGO1_02_162"``); the
    knocked-down/out gene symbol is the token before the first underscore.
    Every row already represents a differentially-expressed gene following
    that perturbation (Harmonizome's 'crisp' edge list is pre-thresholded),
    so no additional significance filtering is applied; the 'threshold'
    column's sign (+1/-1) encodes up/down-regulation direction only, which
    is discarded here (edges are compared on pair membership, not sign).
    """
    try:
        resp = requests.get(url, timeout=timeout)
        resp.raise_for_status()
        raw = gzip.decompress(resp.content)
        df = pd.read_csv(io.BytesIO(raw), sep="\t", skiprows=[1])
    except Exception:
        logger.exception("KnockTF download/parse failed from %s; treating as unavailable.", url)
        return None

    required = {"TF", "Gene"}
    if not required.issubset(df.columns):
        logger.error("KnockTF file missing expected columns %s; got %s", required, df.columns.tolist())
        return None

    df = df.copy()
    df["tf_symbol"] = df["TF"].astype(str).str.split("_").str[0]
    n_pairs = df[["tf_symbol", "Gene"]].drop_duplicates().shape[0]
    logger.info(
        "Downloaded KnockTF (via Harmonizome): %d raw rows, %d unique (TF,target) pairs, %d TFs, %d genes",
        len(df), n_pairs, df["tf_symbol"].nunique(), df["Gene"].nunique(),
    )
    return df


def build_reference_network(
    df: pd.DataFrame, source_col: str, target_col: str, name: str, source_description: str
) -> ReferenceNetwork:
    """Reduce a raw reference DataFrame to a directed pair set + gene vocabulary."""
    src = df[source_col].astype(str)
    tgt = df[target_col].astype(str)
    pairs = set(zip(src, tgt))
    genes = set(src) | set(tgt)
    return ReferenceNetwork(
        name=name, pairs=pairs, genes=genes, n_raw_rows=len(df), source_description=source_description
    )


def tag_edge_support(
    edges: pd.DataFrame, reference: ReferenceNetwork, tf_col: str = "TF", target_col: str = "target"
) -> pd.Series:
    """Tag each edge against one reference network.

    Categories (see module docstring for the "contradicted" caveat):
      - "unevaluable": TF or target absent from the reference's gene vocabulary.
      - "supported": (TF, target) present in the reference (any sign).
      - "contradicted": (TF, target) absent but the reverse pair (target, TF)
        is present -- directional evidence points the other way.
      - "not_found_in_reference": both genes evaluable, neither direction found.
        This is NOT evidence the edge is false.
    """
    tfs = edges[tf_col].astype(str).to_numpy()
    tgts = edges[target_col].astype(str).to_numpy()
    statuses = np.empty(len(edges), dtype=object)
    for i, (tf, tgt) in enumerate(zip(tfs, tgts)):
        if tf not in reference.genes or tgt not in reference.genes:
            statuses[i] = "unevaluable"
        elif (tf, tgt) in reference.pairs:
            statuses[i] = "supported"
        elif (tgt, tf) in reference.pairs:
            statuses[i] = "contradicted"
        else:
            statuses[i] = "not_found_in_reference"
    return pd.Series(statuses, index=edges.index, name=f"{reference.name}_status")


def precision_on_evaluable(status: pd.Series) -> dict:
    """precision = supported / evaluable, plus the raw counts behind it."""
    evaluable = status[status != "unevaluable"]
    n_evaluable = len(evaluable)
    n_supported = int((evaluable == "supported").sum())
    n_contradicted = int((evaluable == "contradicted").sum())
    return {
        "n_selected": len(status),
        "n_evaluable": n_evaluable,
        "n_supported": n_supported,
        "n_contradicted": n_contradicted,
        "n_not_found": n_evaluable - n_supported - n_contradicted,
        "precision": (n_supported / n_evaluable) if n_evaluable > 0 else float("nan"),
    }


CandidateAdjacency = tuple[dict[str, list[str]], dict[str, list[str]]]


def build_candidate_adjacency(candidate_pairs: set[tuple[str, str]]) -> CandidateAdjacency:
    """Precompute TF->[valid targets] and target->[valid TFs] from the candidate universe.

    Building this once and reusing it across every null replicate (rather
    than rebuilding it per call) is what makes :func:`degree_preserving_null`
    tractable at pilot scale -- see that function's docstring for why a
    naive "pick two random edges and check" proposal is far too low-yield
    against a candidate universe with realistic (sparse) TF/target density.
    """
    targets_by_tf: dict[str, list[str]] = {}
    tfs_by_target: dict[str, list[str]] = {}
    for tf, tgt in candidate_pairs:
        targets_by_tf.setdefault(tf, []).append(tgt)
        tfs_by_target.setdefault(tgt, []).append(tf)
    return targets_by_tf, tfs_by_target


def degree_preserving_null(
    edge_pairs: list[tuple[str, str]],
    candidate_pairs: set[tuple[str, str]],
    candidate_adjacency: CandidateAdjacency,
    seed: int,
    swap_multiplier: int = 5,
    max_attempt_multiplier: int = 150,
) -> tuple[list[tuple[str, str]], dict]:
    """Randomize a directed edge list via degree-preserving double-edge swaps.

    Configuration-model-style double edge swap: repeatedly pick an edge
    (u1,v1), propose a replacement target v2 drawn from ``targets_by_tf[u1]``
    (the TF's *actual* candidate targets in the baseline universe, not an
    arbitrary gene), find another edge (u2,v2) currently using that target,
    and -- if valid -- swap to (u1,v2) and (u2,v1). This preserves every
    node's out-degree (as a regulator) and in-degree (as a target) exactly
    -- see ``tests/test_evaluation.py`` for a regression test on that
    invariant.

    Restricting the *proposal* itself to a TF's real candidate targets
    (rather than proposing uniformly at random over all edges and checking
    membership after the fact) is essential at this candidate universe's
    density: an early implementation that proposed uniformly at random and
    filtered by candidate-universe membership achieved under 5% of its
    target swap count even after a 300x-per-edge attempt budget, because
    the baseline candidate universe (155,477 pairs over 1385 TFs x up to
    2737 targets, ~4% density) makes a uniformly-proposed replacement pair
    valid only a few percent of the time, and *both* proposed edges must be
    valid simultaneously. Restricting the proposal to real neighbors of u1
    guarantees the first half of that check by construction.

    Returns the randomized edge list plus a diagnostics dict recording how
    many of the ``swap_multiplier * len(edge_pairs)`` targeted swaps
    actually succeeded (saturation can still make full mixing unreachable
    for small edge sets or a locally sparse universe; this is logged rather
    than silently accepted -- see ``degree_preserving_null_diagnostics``
    columns in ``tables/enrichment_null_summary.csv``).
    """
    targets_by_tf, _tfs_by_target = candidate_adjacency
    rng = np.random.default_rng(seed)
    edges = list(edge_pairs)
    n = len(edges)
    if n < 2:
        return edges, {"target_swaps": 0, "successful_swaps": 0, "attempts": 0}

    edge_set = set(edges)
    edges_by_target: dict[str, set[int]] = {}
    for idx, (_tf, tgt) in enumerate(edges):
        edges_by_target.setdefault(tgt, set()).add(idx)

    target_swaps = swap_multiplier * n
    max_attempts = max_attempt_multiplier * n
    attempts = 0
    successful = 0

    while successful < target_swaps and attempts < max_attempts:
        attempts += 1
        i = int(rng.integers(0, n))
        u1, v1 = edges[i]

        cand_targets = targets_by_tf.get(u1)
        if not cand_targets:
            continue
        v2 = cand_targets[int(rng.integers(0, len(cand_targets)))]
        if v2 == v1:
            continue

        candidates_j = edges_by_target.get(v2)
        if not candidates_j:
            continue  # no current edge uses v2 as its target -- nothing to trade with
        j = next(iter(candidates_j)) if len(candidates_j) == 1 else tuple(candidates_j)[int(rng.integers(0, len(candidates_j)))]
        if j == i:
            continue
        u2, v2_actual = edges[j]

        if u1 == u2:
            continue
        new1, new2 = (u1, v2), (u2, v1)
        if new1[0] == new1[1] or new2[0] == new2[1]:
            continue  # would create a self-loop
        if new2 in edge_set:
            continue  # new1 is guaranteed fresh (v2 was v1's replacement, u1's edge changes target)
        if new2 not in candidate_pairs:
            continue  # (u2, v1) must also be a real, scored candidate pair

        edge_set.discard((u1, v1))
        edge_set.discard((u2, v2_actual))
        edge_set.add(new1)
        edge_set.add(new2)
        edges[i] = new1
        edges[j] = new2
        edges_by_target[v1].discard(i)
        edges_by_target.setdefault(v1, set()).add(j)
        edges_by_target[v2].discard(j)
        edges_by_target.setdefault(v2, set()).add(i)
        successful += 1

    diagnostics = {"target_swaps": target_swaps, "successful_swaps": successful, "attempts": attempts}
    if successful < target_swaps:
        logger.warning(
            "Degree-preserving null did not reach the target swap count (%d/%d succeeded in %d attempts, "
            "n_edges=%d) -- likely candidate-universe saturation at this network size; null may be under-mixed.",
            successful, target_swaps, attempts, n,
        )
    return edges, diagnostics


def empirical_p_value(observed: float, null_values: np.ndarray) -> float:
    """One-sided empirical p-value: P(null >= observed), with a +1 continuity correction."""
    null_values = np.asarray(null_values, dtype=float)
    n = len(null_values)
    if n == 0:
        return float("nan")
    return (np.sum(null_values >= observed) + 1) / (n + 1)
