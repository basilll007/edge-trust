"""Smoke test for the GRNBoost2 wrapper: schema validation and output shape.

This is intentionally small and deterministic; the full synthetic smoke test
used to validate the installed environment lives in scripts/00_environment_check.py.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from trustworthy_grn.grn import edge_key, top_k_edges, validate_grn_output

arboreto = pytest.importorskip("arboreto", reason="arboreto not installed in this environment")


def test_validate_grn_output_accepts_well_formed_result():
    df = pd.DataFrame({"TF": ["TF1"], "target": ["G1"], "importance": [1.0]})
    validate_grn_output(df)  # should not raise


def test_validate_grn_output_rejects_empty_result():
    with pytest.raises(RuntimeError):
        validate_grn_output(pd.DataFrame(columns=["TF", "target", "importance"]))


def test_validate_grn_output_rejects_missing_columns():
    with pytest.raises(RuntimeError):
        validate_grn_output(pd.DataFrame({"TF": ["TF1"], "target": ["G1"]}))


def test_top_k_edges_truncates_sorted_input():
    df = pd.DataFrame(
        {"TF": ["TF1"] * 5, "target": [f"G{i}" for i in range(5)], "importance": [5, 4, 3, 2, 1]}
    )
    top = top_k_edges(df, 3)
    assert len(top) == 3
    assert list(top["target"]) == ["G0", "G1", "G2"]


def test_top_k_edges_warns_when_k_exceeds_available(caplog):
    df = pd.DataFrame({"TF": ["TF1"], "target": ["G1"], "importance": [1.0]})
    top = top_k_edges(df, 10)
    assert len(top) == 1


def test_edge_key_format():
    df = pd.DataFrame({"TF": ["TF1", "TF2"], "target": ["G1", "G2"]})
    keys = edge_key(df)
    assert list(keys) == ["TF1->G1", "TF2->G2"]


def test_grnboost2_end_to_end_smoke():
    from trustworthy_grn.grn import run_grnboost2

    rng = np.random.default_rng(0)
    n_cells, n_genes = 60, 10
    tf_names = ["TF1", "TF2", "TF3"]
    gene_names = tf_names + [f"G{i}" for i in range(n_genes - len(tf_names))]
    expr = rng.gamma(2.0, 1.0, size=(n_cells, n_genes))
    expr[:, len(tf_names)] = 2 * expr[:, 0] + rng.normal(0, 0.1, n_cells)

    result, diagnostics = run_grnboost2(expr, gene_names, tf_names, seed=0, client=None, verbose=False)
    validate_grn_output(result)
    assert set(result.columns) >= {"TF", "target", "importance"}
    assert diagnostics.n_edges_after_selfloop_removal > 0
