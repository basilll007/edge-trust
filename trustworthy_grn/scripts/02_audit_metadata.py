#!/usr/bin/env python
"""Audit adata.obs metadata: identify donor/condition/cell-type/batch columns and tabulate counts.

Outputs
-------
tables/dataset_overview.csv
tables/obs_columns.csv
tables/var_columns.csv
tables/cell_counts_by_donor_condition_celltype.csv
tables/cell_counts_by_donor.csv
tables/cell_counts_by_condition.csv
tables/cell_counts_by_celltype.csv
reports/data_audit.md
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import anndata as ad
import pandas as pd

from trustworthy_grn.config import load_config, resolve_path
from trustworthy_grn.logging_utils import log_run_footer, setup_logger
from trustworthy_grn.metadata import audit_obs, cross_tab_counts
from trustworthy_grn.preprocessing import detect_expression_state


def main() -> None:
    logger = setup_logger("02_audit_metadata")
    config = load_config()

    raw_path = resolve_path(config, "data", "raw", "kang_2018_original.h5ad")
    if not raw_path.exists():
        raise FileNotFoundError(f"Raw dataset not found at {raw_path}; run 01_download_data.py first.")

    logger.info("Loading raw dataset from %s", raw_path)
    adata = ad.read_h5ad(raw_path)
    logger.info("Loaded adata.shape=%s", adata.shape)

    expr_state = detect_expression_state(adata)
    audit = audit_obs(adata.obs)

    tables_dir = resolve_path(config, "tables")
    tables_dir.mkdir(parents=True, exist_ok=True)

    overview = pd.DataFrame(
        [
            {"field": "n_obs", "value": adata.n_obs},
            {"field": "n_vars", "value": adata.n_vars},
            {"field": "X_expression_state", "value": expr_state["state"]},
            {"field": "X_is_integer_like", "value": expr_state["is_integer_like"]},
            {"field": "has_raw_layer", "value": expr_state["has_raw_layer"]},
            {"field": "layers", "value": ", ".join(str(x) for x in expr_state["layers"])},
            {"field": "donor_col", "value": audit.donor_col},
            {"field": "condition_col", "value": audit.condition_col},
            {"field": "celltype_col", "value": audit.celltype_col},
            {"field": "batch_col", "value": audit.batch_col},
            {"field": "n_donors", "value": adata.obs[audit.donor_col].nunique() if audit.donor_col else None},
            {"field": "n_conditions", "value": adata.obs[audit.condition_col].nunique() if audit.condition_col else None},
            {"field": "n_celltypes", "value": adata.obs[audit.celltype_col].nunique() if audit.celltype_col else None},
        ]
    )
    overview.to_csv(tables_dir / "dataset_overview.csv", index=False)

    audit.column_summary.to_csv(tables_dir / "obs_columns.csv", index=False)
    adata.var.reset_index().to_csv(tables_dir / "var_columns.csv", index=False)

    if not all([audit.donor_col, audit.condition_col, audit.celltype_col]):
        logger.error(
            "Could not confidently identify all required columns: donor=%s condition=%s celltype=%s",
            audit.donor_col, audit.condition_col, audit.celltype_col,
        )
        raise SystemExit("Metadata audit could not identify required columns with high confidence.")

    triple = (
        adata.obs.groupby([audit.donor_col, audit.condition_col, audit.celltype_col], observed=True)
        .size()
        .rename("n_cells")
        .reset_index()
    )
    triple.to_csv(tables_dir / "cell_counts_by_donor_condition_celltype.csv", index=False)

    cross_tab_counts(adata.obs, audit.donor_col).to_csv(tables_dir / "cell_counts_by_donor.csv", index=False)
    cross_tab_counts(adata.obs, audit.condition_col).to_csv(tables_dir / "cell_counts_by_condition.csv", index=False)
    cross_tab_counts(adata.obs, audit.celltype_col).to_csv(tables_dir / "cell_counts_by_celltype.csv", index=False)

    donor_condition_heatmap = cross_tab_counts(adata.obs, audit.donor_col, audit.condition_col)
    donor_celltype_heatmap = cross_tab_counts(adata.obs, audit.donor_col, audit.celltype_col)

    from trustworthy_grn.plotting import heatmap_figure

    fig_dir = resolve_path(config, "figures", "metadata")
    heatmap_figure(donor_condition_heatmap, "Donor x Condition cell counts", fig_dir / "donor_by_condition_heatmap")
    heatmap_figure(donor_celltype_heatmap, "Donor x Cell type cell counts", fig_dir / "donor_by_celltype_heatmap")

    report_path = resolve_path(config, "reports", "data_audit.md")
    lines = [
        "# Data Audit",
        "",
        f"Dataset shape: {adata.shape[0]} cells x {adata.shape[1]} genes",
        "",
        "## Detected metadata columns",
        f"- donor_col: `{audit.donor_col}`",
        f"- condition_col: `{audit.condition_col}`",
        f"- celltype_col: `{audit.celltype_col}`",
        f"- batch_col: `{audit.batch_col}`",
        f"- qc_cols detected: {audit.qc_cols}",
        "",
        "## Expression matrix diagnostics (adata.X)",
        f"- Numerically inferred state: **{expr_state['state']}**",
        f"- integer-like: {expr_state['is_integer_like']}, min={expr_state['min_val']:.3f}, max={expr_state['max_val']:.3f}",
        f"- has adata.raw: {expr_state['has_raw_layer']}",
        f"- existing layers: {expr_state['layers']}",
        "",
        "## Cell counts by donor",
        cross_tab_counts(adata.obs, audit.donor_col).to_markdown(index=False),
        "",
        "## Cell counts by condition",
        cross_tab_counts(adata.obs, audit.condition_col).to_markdown(index=False),
        "",
        "## Cell counts by cell type",
        cross_tab_counts(adata.obs, audit.celltype_col).to_markdown(index=False),
        "",
        "See `tables/cell_counts_by_donor_condition_celltype.csv` for the full cross-tabulation "
        "used in population selection (script 04).",
    ]
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text("\n".join(str(x) for x in lines), encoding="utf-8")
    logger.info("Wrote data audit report to %s", report_path)

    log_run_footer(logger)


if __name__ == "__main__":
    main()
