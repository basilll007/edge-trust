"""Deterministic, donor-aware resampling utilities.

All functions here take an explicit ``seed`` and are pure with respect to
the input AnnData/obs (they return index arrays or copies, never mutate in
place), so that a stability run can be exactly reproduced from
(config, seed) alone.
"""

from __future__ import annotations

import logging

import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)


def cells_per_donor(obs: pd.DataFrame, donor_col: str) -> pd.Series:
    """Return the number of cells available for each donor.

    Guards against a pandas categorical-dtype pitfall: if ``donor_col`` is a
    category dtype (as it typically is when read from AnnData/h5ad) and the
    caller has already filtered ``obs`` down to a subset of donors (e.g. a
    leave-one-donor-out fold), unused categories still carry their original
    labels. ``Series.value_counts()`` on a categorical Series reports every
    known category -- including ones with zero rows actually present -- so
    a naive call would report the excluded donor(s) as having 0 cells and
    make every downstream balancing check spuriously fail. Removing unused
    categories first ensures only donors actually present in ``obs`` appear.
    """
    series = obs[donor_col]
    if isinstance(series.dtype, pd.CategoricalDtype):
        series = series.cat.remove_unused_categories()
    return series.value_counts()


def balanced_donor_sample(
    obs: pd.DataFrame,
    donor_col: str,
    n_per_donor: int,
    seed: int,
) -> np.ndarray:
    """Sample exactly ``n_per_donor`` cells (without replacement) from each donor.

    Raises if any donor has fewer than ``n_per_donor`` cells -- callers must
    first restrict to donors meeting the minimum-count threshold and choose
    ``n_per_donor <= min(counts)``.
    """
    rng = np.random.default_rng(seed)
    counts = cells_per_donor(obs, donor_col)
    too_small = counts[counts < n_per_donor]
    if len(too_small):
        raise ValueError(
            f"Donors with fewer than {n_per_donor} cells cannot be balanced: {too_small.to_dict()}"
        )

    selected = []
    for donor, group in obs.groupby(donor_col, observed=True):
        idx = group.index.to_numpy()
        chosen = rng.choice(idx, size=n_per_donor, replace=False)
        selected.append(chosen)
    result = np.concatenate(selected)
    rng.shuffle(result)
    return result


def stratified_cell_subsample(
    obs: pd.DataFrame,
    donor_col: str,
    fraction: float,
    seed: int,
) -> np.ndarray:
    """Sample ``fraction`` of cells from *every* donor (donor-stratified subsampling).

    This models random cell subsampling while keeping donor composition
    fixed -- it is NOT donor-aware resampling and must not be described as
    testing donor generalization.
    """
    if not 0 < fraction <= 1:
        raise ValueError(f"fraction must be in (0, 1], got {fraction}")
    rng = np.random.default_rng(seed)
    selected = []
    for donor, group in obs.groupby(donor_col, observed=True):
        idx = group.index.to_numpy()
        n = max(1, int(round(len(idx) * fraction)))
        chosen = rng.choice(idx, size=n, replace=False)
        selected.append(chosen)
    result = np.concatenate(selected)
    rng.shuffle(result)
    return result


def donor_subset(
    donors: list,
    subset_size: int,
    seed: int,
) -> list:
    """Sample ``subset_size`` donors (without replacement) from ``donors``."""
    if subset_size > len(donors):
        raise ValueError(f"subset_size {subset_size} exceeds available donors ({len(donors)})")
    rng = np.random.default_rng(seed)
    chosen = rng.choice(np.array(donors, dtype=object), size=subset_size, replace=False)
    return list(chosen)


def leave_one_donor_out_folds(donors: list) -> list[tuple]:
    """Return one (held_out_donor, retained_donors) tuple per donor.

    NOTE: these folds overlap heavily (each pair shares n-2 donors) and must
    not be treated as independent observations when aggregating stability.
    """
    donors = list(donors)
    folds = []
    for held_out in donors:
        retained = [d for d in donors if d != held_out]
        folds.append((held_out, retained))
    return folds


def resolve_balanced_n(
    obs: pd.DataFrame,
    donor_col: str,
    retained_donors: list,
    max_per_donor: int,
    min_per_donor: int,
) -> int:
    """Compute the balanced per-donor cell count: min(max_per_donor, min available count).

    Raises if the smallest retained donor falls below ``min_per_donor`` --
    callers should have already excluded such donors and documented the
    exclusion rule.
    """
    counts = cells_per_donor(obs[obs[donor_col].isin(retained_donors)], donor_col)
    smallest = int(counts.min())
    if smallest < min_per_donor:
        raise ValueError(
            f"Smallest retained donor has {smallest} cells, below minimum {min_per_donor}."
        )
    return min(max_per_donor, smallest)
