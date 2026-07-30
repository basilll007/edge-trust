"""Unit tests for donor-aware sampling utilities."""

import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from trustworthy_grn.sampling import (
    balanced_donor_sample,
    cells_per_donor,
    donor_subset,
    leave_one_donor_out_folds,
    pooled_cell_subsample,
    resolve_balanced_n,
    stratified_cell_subsample,
)


def _obs(counts: dict) -> pd.DataFrame:
    rows = []
    for donor, n in counts.items():
        rows.extend({"donor": donor} for _ in range(n))
    return pd.DataFrame(rows, index=[f"cell{i}" for i in range(sum(counts.values()))])


def test_balanced_donor_sample_exact_count_per_donor():
    obs = _obs({"d1": 50, "d2": 60, "d3": 40})
    idx = balanced_donor_sample(obs, "donor", n_per_donor=30, seed=1)
    sampled = obs.loc[idx]
    assert (sampled["donor"].value_counts() == 30).all()
    assert len(idx) == 90


def test_balanced_donor_sample_raises_if_donor_too_small():
    obs = _obs({"d1": 10, "d2": 60})
    with pytest.raises(ValueError):
        balanced_donor_sample(obs, "donor", n_per_donor=30, seed=1)


def test_balanced_donor_sample_deterministic_given_seed():
    obs = _obs({"d1": 50, "d2": 50})
    idx1 = balanced_donor_sample(obs, "donor", n_per_donor=20, seed=42)
    idx2 = balanced_donor_sample(obs, "donor", n_per_donor=20, seed=42)
    assert set(idx1) == set(idx2)


def test_stratified_cell_subsample_keeps_all_donors():
    obs = _obs({"d1": 100, "d2": 100, "d3": 100})
    idx = stratified_cell_subsample(obs, "donor", fraction=0.8, seed=7)
    sampled = obs.loc[idx]
    assert set(sampled["donor"].unique()) == {"d1", "d2", "d3"}
    assert (sampled["donor"].value_counts() == 80).all()


def test_stratified_cell_subsample_rejects_bad_fraction():
    obs = _obs({"d1": 10})
    with pytest.raises(ValueError):
        stratified_cell_subsample(obs, "donor", fraction=1.5, seed=1)


def test_pooled_cell_subsample_ignores_donor_identity():
    # Correctness-gate regression test: S_cell must come from donor-agnostic
    # pooled subsampling, not per-donor-stratified subsampling. A pooled draw
    # is NOT guaranteed to preserve each donor's exact fraction -- across many
    # seeds, per-donor retained fractions should vary (unlike the stratified
    # function, which forces an identical fraction every time).
    obs = _obs({"d1": 900, "d2": 100})
    fractions_d1 = []
    for seed in range(30):
        idx = pooled_cell_subsample(obs, fraction=0.5, seed=seed)
        sampled = obs.loc[idx]
        n_d1 = int((sampled["donor"] == "d1").sum())
        fractions_d1.append(n_d1 / 900)
    assert len(set(round(f, 3) for f in fractions_d1)) > 1, (
        "pooled_cell_subsample produced an identical d1 retention fraction across "
        "all seeds -- it should not be donor-stratified"
    )


def test_pooled_cell_subsample_total_size_and_determinism():
    obs = _obs({"d1": 100, "d2": 100})
    idx = pooled_cell_subsample(obs, fraction=0.8, seed=3)
    assert len(idx) == 160
    idx_again = pooled_cell_subsample(obs, fraction=0.8, seed=3)
    assert set(idx) == set(idx_again)


def test_pooled_cell_subsample_rejects_bad_fraction():
    obs = _obs({"d1": 10})
    with pytest.raises(ValueError):
        pooled_cell_subsample(obs, fraction=0.0, seed=1)


def test_donor_subset_size_and_no_replacement():
    donors = ["d1", "d2", "d3", "d4"]
    chosen = donor_subset(donors, subset_size=3, seed=5)
    assert len(chosen) == 3
    assert len(set(chosen)) == 3
    assert set(chosen).issubset(set(donors))


def test_donor_subset_raises_if_too_large():
    with pytest.raises(ValueError):
        donor_subset(["d1", "d2"], subset_size=3, seed=1)


def test_leave_one_donor_out_folds_cover_every_donor():
    donors = ["d1", "d2", "d3"]
    folds = leave_one_donor_out_folds(donors)
    assert len(folds) == 3
    held_outs = [f[0] for f in folds]
    assert set(held_outs) == set(donors)
    for held_out, retained in folds:
        assert held_out not in retained
        assert len(retained) == len(donors) - 1


def test_resolve_balanced_n_uses_min_of_max_and_smallest_donor():
    obs = _obs({"d1": 500, "d2": 120, "d3": 300})
    n = resolve_balanced_n(obs, "donor", ["d1", "d2", "d3"], max_per_donor=500, min_per_donor=100)
    assert n == 120


def test_resolve_balanced_n_raises_below_minimum():
    obs = _obs({"d1": 500, "d2": 50})
    with pytest.raises(ValueError):
        resolve_balanced_n(obs, "donor", ["d1", "d2"], max_per_donor=500, min_per_donor=100)


def test_cells_per_donor_ignores_unused_categories_after_subsetting():
    # Regression test: a categorical donor column that still carries a
    # held-out donor's category (e.g. a leave-one-donor-out fold) must not
    # report that donor as present with 0 cells.
    obs = _obs({"d1": 200, "d2": 200, "d3": 200})
    obs["donor"] = obs["donor"].astype("category")
    subset = obs[obs["donor"] != "d3"]  # d3's category label lingers on the dtype
    assert "d3" in subset["donor"].cat.categories

    counts = cells_per_donor(subset, "donor")
    assert "d3" not in counts.index
    assert set(counts.index) == {"d1", "d2"}


def test_resolve_balanced_n_handles_leftover_categorical_donor():
    obs = _obs({"d1": 500, "d2": 120, "d3": 300})
    obs["donor"] = obs["donor"].astype("category")
    retained = obs[obs["donor"] != "d3"]  # simulates a leave-one-donor-out fold
    n = resolve_balanced_n(retained, "donor", ["d1", "d2"], max_per_donor=500, min_per_donor=100)
    assert n == 120


def test_balanced_donor_sample_handles_leftover_categorical_donor():
    obs = _obs({"d1": 200, "d2": 200, "d3": 200})
    obs["donor"] = obs["donor"].astype("category")
    retained = obs[obs["donor"] != "d3"]
    idx = balanced_donor_sample(retained, "donor", n_per_donor=150, seed=1)
    sampled = retained.loc[idx]
    assert (sampled["donor"].value_counts().loc[["d1", "d2"]] == 150).all()
