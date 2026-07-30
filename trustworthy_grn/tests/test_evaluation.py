"""Unit tests for the held-out biological-recovery evaluation utilities."""

import sys
from collections import Counter
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from trustworthy_grn.evaluation import (
    build_candidate_adjacency,
    build_reference_network,
    degree_preserving_null,
    empirical_p_value,
    precision_on_evaluable,
    tag_edge_support,
)


def _candidate_universe():
    # A small but non-trivial TF x target universe with enough slack for swaps.
    tfs = ["TF1", "TF2", "TF3", "TF4"]
    targets = [f"G{i}" for i in range(1, 13)]
    pairs = set()
    for i, tf in enumerate(tfs):
        for tgt in targets[i * 2 : i * 2 + 6]:
            pairs.add((tf, tgt))
    # ensure a bit of overlap between TFs' candidate targets so swaps are possible
    pairs.add(("TF1", "G7"))
    pairs.add(("TF2", "G3"))
    pairs.add(("TF3", "G9"))
    pairs.add(("TF4", "G5"))
    return pairs


def test_degree_preserving_null_preserves_out_and_in_degree():
    candidate_pairs = _candidate_universe()
    edge_pairs = [("TF1", "G1"), ("TF1", "G2"), ("TF2", "G3"), ("TF2", "G4"), ("TF3", "G9"), ("TF4", "G5")]
    adjacency = build_candidate_adjacency(candidate_pairs)

    null_edges, diag = degree_preserving_null(
        edge_pairs, candidate_pairs, adjacency, seed=1, swap_multiplier=10, max_attempt_multiplier=500
    )

    out_before = Counter(tf for tf, _ in edge_pairs)
    out_after = Counter(tf for tf, _ in null_edges)
    in_before = Counter(tgt for _, tgt in edge_pairs)
    in_after = Counter(tgt for _, tgt in null_edges)

    assert out_before == out_after
    assert in_before == in_after
    assert len(null_edges) == len(edge_pairs)
    assert len(set(null_edges)) == len(null_edges), "null must not contain duplicate edges"
    for tf, tgt in null_edges:
        assert tf != tgt, "null must not contain self-loops"


def test_degree_preserving_null_only_uses_candidate_pairs():
    candidate_pairs = _candidate_universe()
    edge_pairs = [("TF1", "G1"), ("TF1", "G2"), ("TF2", "G3"), ("TF2", "G4")]
    adjacency = build_candidate_adjacency(candidate_pairs)

    null_edges, _ = degree_preserving_null(
        edge_pairs, candidate_pairs, adjacency, seed=2, swap_multiplier=10, max_attempt_multiplier=500
    )
    assert all(pair in candidate_pairs for pair in null_edges)


def test_degree_preserving_null_deterministic_given_seed():
    candidate_pairs = _candidate_universe()
    edge_pairs = [("TF1", "G1"), ("TF1", "G2"), ("TF2", "G3"), ("TF2", "G4"), ("TF3", "G9")]
    adjacency = build_candidate_adjacency(candidate_pairs)

    a, _ = degree_preserving_null(edge_pairs, candidate_pairs, adjacency, seed=42)
    b, _ = degree_preserving_null(edge_pairs, candidate_pairs, adjacency, seed=42)
    assert a == b


def test_degree_preserving_null_small_edge_list_is_noop():
    candidate_pairs = _candidate_universe()
    adjacency = build_candidate_adjacency(candidate_pairs)
    edge_pairs = [("TF1", "G1")]
    null_edges, diag = degree_preserving_null(edge_pairs, candidate_pairs, adjacency, seed=1)
    assert null_edges == edge_pairs
    assert diag["successful_swaps"] == 0


def test_tag_edge_support_categories():
    ref = build_reference_network(
        pd.DataFrame({"source": ["TF1", "TF2"], "target": ["G1", "G2"]}), "source", "target", "ref", "test"
    )
    edges = pd.DataFrame(
        {
            "TF": ["TF1", "TF2", "TF1", "TFX"],
            "target": ["G1", "G1", "G2", "G1"],
        }
    )
    # TF1->G1: supported (present in ref)
    # TF2->G1: reverse (G1->TF2? no) -- ref has TF2->G2 only, so TF2->G1 has no forward
    #   and reverse (G1,TF2) not in ref pairs either -> not_found_in_reference
    # TF1->G2: reverse pair (G2,TF1)? ref pairs are (TF1,G1),(TF2,G2) -- forward TF1->G2 absent,
    #   reverse G2->TF1 absent too -> not_found_in_reference
    # TFX->G1: TFX not in ref.genes -> unevaluable
    status = tag_edge_support(edges, ref)
    assert status.tolist() == ["supported", "not_found_in_reference", "not_found_in_reference", "unevaluable"]


def test_tag_edge_support_contradicted_is_reverse_direction_only():
    ref = build_reference_network(
        pd.DataFrame({"source": ["G1"], "target": ["TF1"]}), "source", "target", "ref", "test"
    )
    edges = pd.DataFrame({"TF": ["TF1"], "target": ["G1"]})
    status = tag_edge_support(edges, ref)
    assert status.tolist() == ["contradicted"]


def test_precision_on_evaluable_excludes_unevaluable():
    status = pd.Series(["supported", "supported", "not_found_in_reference", "contradicted", "unevaluable", "unevaluable"])
    stats = precision_on_evaluable(status)
    assert stats["n_selected"] == 6
    assert stats["n_evaluable"] == 4
    assert stats["n_supported"] == 2
    assert stats["n_contradicted"] == 1
    assert stats["n_not_found"] == 1
    assert stats["precision"] == pytest.approx(0.5)


def test_precision_on_evaluable_all_unevaluable_is_nan():
    status = pd.Series(["unevaluable", "unevaluable"])
    stats = precision_on_evaluable(status)
    assert stats["n_evaluable"] == 0
    assert stats["precision"] != stats["precision"]  # NaN


def test_matched_k_truncation_is_exact_and_monotonic():
    # A ranking's top-500 must be a strict subset of its top-1000, etc. --
    # this is what "truncated to a common edge count" depends on.
    df = pd.DataFrame({"TF": [f"TF{i}" for i in range(2000)], "target": [f"G{i}" for i in range(2000)], "score": list(range(2000, 0, -1))})
    df = df.sort_values(["score"], ascending=False).reset_index(drop=True)
    top_500 = df.head(500)
    top_1000 = df.head(1000)
    assert len(top_500) == 500
    assert len(top_1000) == 1000
    assert set(zip(top_500["TF"], top_500["target"])).issubset(set(zip(top_1000["TF"], top_1000["target"])))


def test_empirical_p_value_bounds():
    import numpy as np

    null = np.array([0.1, 0.2, 0.3, 0.4, 0.5])
    assert empirical_p_value(1.0, null) == pytest.approx(1 / 6)  # nothing >= 1.0
    assert empirical_p_value(0.0, null) == pytest.approx(1.0)  # everything >= 0.0
