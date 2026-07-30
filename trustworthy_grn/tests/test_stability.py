"""Unit tests for edge-level stability scoring: frequency, Delta, T_stab, checksums."""

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from trustworthy_grn.io import sha256_file
from trustworthy_grn.stability import (
    combine_stability_scores,
    high_delta_edges,
    high_joint_stability_edges,
    selection_frequency,
)


def _edges(pairs: list[tuple[str, str, float]]) -> pd.DataFrame:
    return pd.DataFrame(pairs, columns=["TF", "target", "importance"])


def test_selection_frequency_basic():
    run1 = _edges([("TF1", "G1", 5.0), ("TF2", "G2", 3.0)])
    run2 = _edges([("TF1", "G1", 4.5)])
    freq = selection_frequency([run1, run2], ["r1", "r2"])
    assert freq.loc["TF1->G1", "selection_frequency"] == 1.0
    assert freq.loc["TF2->G2", "selection_frequency"] == 0.5
    assert freq.loc["TF1->G1", "median_importance"] == pytest_approx(4.75)


def pytest_approx(x, tol=1e-6):
    class _Approx:
        def __eq__(self, other):
            return abs(other - x) < tol

    return _Approx()


def test_selection_frequency_empty_runs():
    freq = selection_frequency([], [])
    assert freq.empty


def test_combine_stability_scores_delta_and_tstab():
    algo = selection_frequency([_edges([("TF1", "G1", 1.0)])], ["a1"])
    cell = selection_frequency(
        [_edges([("TF1", "G1", 1.0)]), _edges([("TF1", "G1", 1.0)])], ["c1", "c2"]
    )  # S_cell = 1.0
    rep = selection_frequency([_edges([("TF1", "G1", 1.0)]), _edges([])], ["r1", "r2"])  # S_rep = 0.5

    combined = combine_stability_scores(algo, cell, rep)
    row = combined.iloc[0]
    assert row["S_cell"] == 1.0
    assert row["S_rep"] == 0.5
    assert abs(row["Delta"] - 0.5) < 1e-9
    assert abs(row["T_stab"] - 0.5) < 1e-9


def test_combine_stability_scores_unions_edges_across_schemes():
    algo = selection_frequency([_edges([("TF1", "G1", 1.0)])], ["a1"])
    cell = selection_frequency([_edges([("TF2", "G2", 1.0)])], ["c1"])
    rep = selection_frequency([_edges([("TF3", "G3", 1.0)])], ["r1"])
    combined = combine_stability_scores(algo, cell, rep)
    assert len(combined) == 3
    assert set(combined["TF"]) == {"TF1", "TF2", "TF3"}


def test_high_delta_edges_threshold():
    stability = pd.DataFrame(
        {"edge": ["e1", "e2"], "TF": ["t1", "t2"], "target": ["g1", "g2"],
         "S_algo": [1.0, 1.0], "S_cell": [0.9, 0.2], "S_rep": [0.1, 0.15],
         "Delta": [0.8, 0.05], "T_stab": [0.1, 0.15]}
    )
    high = high_delta_edges(stability, delta_threshold=0.3)
    assert list(high["edge"]) == ["e1"]


def test_high_joint_stability_edges_threshold():
    stability = pd.DataFrame(
        {"edge": ["e1", "e2"], "TF": ["t1", "t2"], "target": ["g1", "g2"],
         "S_algo": [1.0, 1.0], "S_cell": [0.9, 0.6], "S_rep": [0.8, 0.55],
         "Delta": [0.1, 0.05], "T_stab": [0.8, 0.55]}
    )
    high = high_joint_stability_edges(stability, t_stab_threshold=0.6)
    assert list(high["edge"]) == ["e1"]


def test_sha256_file_checksum_matches_known_content(tmp_path):
    p = tmp_path / "sample.txt"
    p.write_bytes(b"trustworthy_grn")
    import hashlib

    expected = hashlib.sha256(b"trustworthy_grn").hexdigest()
    assert sha256_file(p) == expected
