"""Exploratory, clearly-labeled biological interpretation support.

Per the study protocol this is NOT part of the pilot stability score
(T_stab = min(S_cell, S_rep) only). CollecTRI is used strictly to annotate
edges as "supported", "not found in this reference", or "unevaluable" --
absence is never treated as evidence of a false edge, and GRNBoost2's
unsigned importance is never used to infer activation/repression.
"""

from __future__ import annotations

import logging

import pandas as pd

logger = logging.getLogger(__name__)


def annotate_with_collectri(edges: pd.DataFrame, collectri: pd.DataFrame | None) -> pd.DataFrame:
    """Label each edge as supported / not_found_in_reference / unevaluable.

    Parameters
    ----------
    edges:
        DataFrame with at least TF, target columns.
    collectri:
        DataFrame with 'source' (TF) and 'target' columns from CollecTRI, or
        ``None`` if it could not be downloaded (all edges become
        'unevaluable').
    """
    out = edges.copy()
    if collectri is None or len(collectri) == 0:
        out["collectri_status"] = "unevaluable"
        logger.warning("CollecTRI reference unavailable; all edges marked unevaluable.")
        return out

    ref_pairs = set(zip(collectri["source"].astype(str), collectri["target"].astype(str)))
    out["collectri_status"] = [
        "supported" if (tf, tgt) in ref_pairs else "not_found_in_reference"
        for tf, tgt in zip(out["TF"].astype(str), out["target"].astype(str))
    ]
    n_supported = int((out["collectri_status"] == "supported").sum())
    logger.info(
        "CollecTRI exploratory annotation: %d/%d edges supported (absence is NOT evidence of a false edge)",
        n_supported,
        len(out),
    )
    return out
