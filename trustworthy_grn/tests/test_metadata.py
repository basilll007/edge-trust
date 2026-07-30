"""Unit tests for metadata-column detection."""

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from trustworthy_grn.metadata import audit_obs, cross_tab_counts


def _sample_obs(n_per_group: int = 30) -> pd.DataFrame:
    donors = [f"donor_{i}" for i in range(6)]
    conditions = ["control", "stimulated"]
    celltypes = ["CD14 Monocyte", "B cell", "T cell"]
    lanes = ["lane1", "lane2"]
    rows = []
    for i, donor in enumerate(donors):
        for cond in conditions:
            for ct in celltypes:
                for _ in range(n_per_group):
                    rows.append(
                        {"ind": donor, "stim": cond, "cell.type": ct, "batch10x": lanes[i % 2]}
                    )
    return pd.DataFrame(rows)


def test_audit_obs_detects_expected_columns():
    obs = _sample_obs()
    audit = audit_obs(obs)
    assert audit.donor_col == "ind"
    assert audit.condition_col == "stim"
    assert audit.celltype_col == "cell.type"
    assert audit.batch_col == "batch10x"


def test_audit_obs_handles_missing_batch_column():
    obs = _sample_obs().drop(columns=["batch10x"])
    audit = audit_obs(obs)
    assert audit.batch_col is None
    assert audit.donor_col == "ind"


def test_cross_tab_counts_single_column():
    obs = _sample_obs()
    counts = cross_tab_counts(obs, "ind")
    assert counts["n_cells"].sum() == len(obs)
    assert set(counts["ind"]) == set(obs["ind"].unique())


def test_cross_tab_counts_two_columns():
    obs = _sample_obs()
    table = cross_tab_counts(obs, "ind", "stim")
    assert table.shape == (6, 2)
    assert table.values.sum() == len(obs)
