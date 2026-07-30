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

    NOTE: this forces every donor to contribute exactly ``fraction`` of its
    own cells to every run, so per-donor representation never varies across
    runs. That is a *donor-aware-by-construction* form of cell resampling
    and is NOT used for S_cell in this project (see :func:`pooled_cell_subsample`
    and the correctness note there) -- it is kept here as a tested utility
    and an illustrative contrast, not as the pilot's cell-subsampling scheme.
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


def pooled_cell_subsample(
    obs: pd.DataFrame,
    fraction: float,
    seed: int,
) -> np.ndarray:
    """Sample ``fraction`` of cells from the whole population, donor identity ignored.

    This is the cell-subsampling scheme used for ``S_cell`` in this project.
    Cells from every donor are pooled into a single population and a simple
    random sample is drawn from that pool -- donor labels play no role in
    which cells are chosen, so a donor contributing disproportionately many
    cells to the balanced/unbalanced population can by chance be over- or
    under-represented in any given draw. That is the intended contrast with
    :func:`stratified_cell_subsample` (which forces equal per-donor
    representation) and with the donor-aware schemes in this module (which
    resample/withhold whole donors): S_cell is meant to model the common,
    naive practice of treating every cell as an independent unit regardless
    of which biological donor it came from, so that Delta = S_cell - S_rep
    isolates the effect of respecting donor identity during resampling
    (pseudoreplication sensitivity), rather than mixing in an unrelated
    "did we preserve donor proportions" effect.
    """
    if not 0 < fraction <= 1:
        raise ValueError(f"fraction must be in (0, 1], got {fraction}")
    rng = np.random.default_rng(seed)
    idx_all = obs.index.to_numpy()
    n = max(1, int(round(len(idx_all) * fraction)))
    return rng.choice(idx_all, size=n, replace=False)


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
