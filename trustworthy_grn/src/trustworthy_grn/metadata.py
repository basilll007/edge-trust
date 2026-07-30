"""Programmatic metadata-column detection and auditing for `AnnData.obs`.

The task explicitly forbids hard-coding one exact set of column names: this
module inspects `adata.obs` and scores candidate columns for donor,
condition, cell-type, and batch semantics using name heuristics plus
value-cardinality checks, so it is reusable across dataset releases that
rename columns (e.g. `ind` vs `donor` vs `patient`).
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field

import pandas as pd

logger = logging.getLogger(__name__)

# Name fragments (lower-cased) that suggest a column plays a given semantic role.
_DONOR_HINTS = ["donor", "ind", "patient", "subject", "individual", "sample_id", "replicate"]
_CONDITION_HINTS = ["stim", "condition", "treatment", "label", "group", "perturb"]
_CELLTYPE_HINTS = ["cell_type", "celltype", "cluster", "cell.type", "annotation", "population"]
_BATCH_HINTS = ["batch", "lane", "chip", "run", "chemistry", "10x", "capture"]


@dataclass
class MetadataAudit:
    """Result of scanning `adata.obs` for the columns needed downstream."""

    donor_col: str | None
    condition_col: str | None
    celltype_col: str | None
    batch_col: str | None
    qc_cols: list[str] = field(default_factory=list)
    all_columns: list[str] = field(default_factory=list)
    column_summary: pd.DataFrame | None = None

    def to_dict(self) -> dict:
        return {
            "donor_col": self.donor_col,
            "condition_col": self.condition_col,
            "celltype_col": self.celltype_col,
            "batch_col": self.batch_col,
            "qc_cols": self.qc_cols,
            "all_columns": self.all_columns,
        }


def _score_column(col_name: str, hints: list[str]) -> int:
    name = col_name.lower()
    return max((len(h) for h in hints if h in name), default=0)


def _best_match(
    obs: pd.DataFrame, hints: list[str], min_unique: int = 1, max_unique: int | None = None
) -> str | None:
    """Return the obs column best matching semantic ``hints`` by name.

    Falls back to ``None`` if nothing scores above zero or cardinality is
    implausible (e.g. a "condition"-like column with 1 unique value, or a
    column with as many unique values as rows, which looks like a cell
    barcode rather than a grouping variable).
    """
    candidates = []
    for col in obs.columns:
        score = _score_column(col, hints)
        if score == 0:
            continue
        try:
            n_unique = obs[col].nunique(dropna=True)
        except TypeError:
            continue
        if n_unique < min_unique:
            continue
        if max_unique is not None and n_unique > max_unique:
            continue
        if n_unique >= len(obs) * 0.9 and len(obs) > 50:
            continue  # looks like a near-unique identifier, not a grouping factor
        candidates.append((score, -abs(n_unique - (max_unique or n_unique)), col))
    if not candidates:
        return None
    candidates.sort(reverse=True)
    return candidates[0][2]


def audit_obs(obs: pd.DataFrame) -> MetadataAudit:
    """Inspect ``adata.obs`` and identify donor/condition/cell-type/batch columns.

    Parameters
    ----------
    obs:
        The `AnnData.obs` dataframe.

    Returns
    -------
    MetadataAudit with the best-guess column names (``None`` if undetected)
    and a per-column summary table for manual review.
    """
    donor_col = _best_match(obs, _DONOR_HINTS, min_unique=2, max_unique=200)
    condition_col = _best_match(obs, _CONDITION_HINTS, min_unique=2, max_unique=20)
    celltype_col = _best_match(obs, _CELLTYPE_HINTS, min_unique=2, max_unique=200)
    batch_col = _best_match(obs, _BATCH_HINTS, min_unique=2, max_unique=200)

    qc_hints = ["n_genes", "n_counts", "total_counts", "pct_counts", "percent.mt", "pct_mito", "n_genes_by_counts"]
    qc_cols = [c for c in obs.columns if any(h in c.lower() for h in qc_hints)]

    rows = []
    for col in obs.columns:
        try:
            n_unique = obs[col].nunique(dropna=True)
        except TypeError:
            n_unique = None
        rows.append(
            {
                "column": col,
                "dtype": str(obs[col].dtype),
                "n_unique": n_unique,
                "example_values": ", ".join(map(str, obs[col].dropna().unique()[:5])),
                "is_donor_guess": col == donor_col,
                "is_condition_guess": col == condition_col,
                "is_celltype_guess": col == celltype_col,
                "is_batch_guess": col == batch_col,
            }
        )
    summary = pd.DataFrame(rows)

    logger.info(
        "Metadata audit: donor_col=%s condition_col=%s celltype_col=%s batch_col=%s",
        donor_col,
        condition_col,
        celltype_col,
        batch_col,
    )

    return MetadataAudit(
        donor_col=donor_col,
        condition_col=condition_col,
        celltype_col=celltype_col,
        batch_col=batch_col,
        qc_cols=qc_cols,
        all_columns=list(obs.columns),
        column_summary=summary,
    )


def cross_tab_counts(
    obs: pd.DataFrame, row_col: str, col_col: str | None = None
) -> pd.DataFrame:
    """Return a count table of ``row_col`` (x ``col_col`` if given)."""
    if col_col is None:
        return obs[row_col].value_counts().rename_axis(row_col).reset_index(name="n_cells")
    return pd.crosstab(obs[row_col], obs[col_col])
