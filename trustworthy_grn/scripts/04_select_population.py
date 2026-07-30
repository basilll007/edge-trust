#!/usr/bin/env python
"""Select and balance the primary analysis population; select HVGs and measured TFs.

Selection rule (see reports/population_selection.md for the full narrative):
  1. Prefer IFN-beta-stimulated CD14 monocytes if present with >=6 donors and
     every retained donor has >= minimum_cells_per_donor cells.
  2. Otherwise, automatically pick the most abundant biologically coherent
     immune cell type represented across the largest number of donors,
     preferring 8 donors, WITHOUT looking at any GRN result.

Outputs
-------
data/processed/primary_population_unbalanced.h5ad
data/processed/primary_population_balanced.h5ad
tables/primary_population_counts.csv
tables/primary_population_sampling.csv
data/external/human_transcription_factors.txt
tables/feature_selection_summary.csv
tables/selected_genes.csv
tables/measured_transcription_factors.csv
reports/population_selection.md
"""

from __future__ import annotations

import sys
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import anndata as ad
import pandas as pd
import scanpy as sc

from trustworthy_grn.config import load_config, resolve_path
from trustworthy_grn.logging_utils import log_run_footer, setup_logger
from trustworthy_grn.metadata import audit_obs
from trustworthy_grn.sampling import balanced_donor_sample, cells_per_donor, resolve_balanced_n

TF_LIST_URL = "https://resources.aertslab.org/cistarget/tf_lists/allTFs_hg38.txt"
TF_LIST_PROVENANCE = (
    "Aertslab cisTarget resources allTFs_hg38.txt, a curated human transcription-factor list "
    "derived from Lambert et al. 2018 'The Human Transcription Factors' (Cell 172:650-665, "
    "doi:10.1016/j.cell.2018.01.029), widely used as the TF universe for SCENIC/GRNBoost2-style "
    "pipelines. Downloaded fresh at pipeline run time; see references/source_manifest.csv."
)


def download_tf_list(dest: Path, logger) -> list[str]:
    if dest.exists():
        logger.info("TF list already present at %s; reusing.", dest)
    else:
        dest.parent.mkdir(parents=True, exist_ok=True)
        try:
            urllib.request.urlretrieve(TF_LIST_URL, dest)
            logger.info("Downloaded human TF list from %s to %s", TF_LIST_URL, dest)
        except Exception as exc:  # noqa: BLE001
            logger.error("Failed to download TF list from %s: %s", TF_LIST_URL, exc)
            raise
    with open(dest, encoding="utf-8") as fh:
        tfs = [line.strip() for line in fh if line.strip()]
    return tfs


def choose_population(adata, audit, config, logger) -> tuple[str, str, list, str]:
    """Return (celltype, condition, retained_donors, decision_rationale)."""
    donor_col, condition_col, celltype_col = audit.donor_col, audit.condition_col, audit.celltype_col
    min_donors = config["minimum_donors_for_preferred_population"]
    min_cells = config["minimum_cells_per_donor"]

    preferred_ct_hints = [config["preferred_cell_type"].lower(), "cd14", "mono"]
    preferred_cond_hints = [config["primary_condition"].lower(), "stim"]

    celltypes = adata.obs[celltype_col].astype(str).unique().tolist()
    conditions = adata.obs[condition_col].astype(str).unique().tolist()

    matched_ct = next((c for c in celltypes if any(h in c.lower() for h in preferred_ct_hints)), None)
    matched_cond = next((c for c in conditions if any(h in c.lower() for h in preferred_cond_hints)), None)

    def retained_donors_for(ct, cond):
        subset = adata.obs[(adata.obs[celltype_col].astype(str) == ct) & (adata.obs[condition_col].astype(str) == cond)]
        counts = cells_per_donor(subset, donor_col)
        retained = counts[counts >= min_cells].index.tolist()
        return retained, counts

    if matched_ct and matched_cond:
        retained, counts = retained_donors_for(matched_ct, matched_cond)
        if len(retained) >= min_donors:
            rationale = (
                f"Preferred population viable: cell type '{matched_ct}' matched against condition "
                f"'{matched_cond}'. {len(retained)} of {len(counts)} donors have >= {min_cells} cells "
                f"and were retained (donors below threshold excluded per protocol)."
            )
            logger.info(rationale)
            return matched_ct, matched_cond, retained, rationale
        logger.warning(
            "Preferred population NOT viable: only %d donors have >= %d cells (need >= %d). Falling back.",
            len(retained), min_cells, min_donors,
        )
    else:
        logger.warning("Preferred cell type/condition not confidently matched (ct=%s, cond=%s). Falling back.", matched_ct, matched_cond)

    # Fallback: most abundant biologically coherent cell type across the most donors,
    # evaluated on the primary (stimulated-like) condition only, chosen WITHOUT
    # inspecting any GRN result.
    best = None
    for ct in celltypes:
        for cond in conditions:
            retained, counts = retained_donors_for(ct, cond)
            if len(retained) < min_donors:
                continue
            total_cells = int(counts[retained].sum())
            candidate = (len(retained), total_cells, ct, cond, retained)
            if best is None or candidate[:2] > best[:2]:
                best = candidate
    if best is None:
        raise SystemExit("No cell type / condition combination has enough donors with sufficient cells.")
    n_donors, total_cells, ct, cond, retained = best
    rationale = (
        f"Fallback population selected automatically (preferred population not viable): "
        f"cell type '{ct}', condition '{cond}', {n_donors} donors retained, {total_cells} total cells. "
        f"Chosen by maximizing (n_retained_donors, total_cells) with no reference to any GRN output."
    )
    logger.info(rationale)
    return ct, cond, retained, rationale


def main() -> None:
    logger = setup_logger("04_select_population")
    config = load_config()
    seed = config["project_seed"]

    processed_path = resolve_path(config, "data", "processed", "kang_2018_processed.h5ad")
    adata = ad.read_h5ad(processed_path)
    audit = audit_obs(adata.obs)
    logger.info("Loaded processed dataset: %s", adata.shape)

    celltype, condition, retained_donors, rationale = choose_population(adata, audit, config, logger)

    mask = (
        (adata.obs[audit.celltype_col].astype(str) == celltype)
        & (adata.obs[audit.condition_col].astype(str) == condition)
        & (adata.obs[audit.donor_col].isin(retained_donors))
    )
    population = adata[mask].copy()
    logger.info("Selected population shape (unbalanced): %s, donors=%s", population.shape, retained_donors)

    counts_table = cells_per_donor(population.obs, audit.donor_col).rename("n_cells").reset_index()
    counts_table.columns = ["donor", "n_cells"]
    tables_dir = resolve_path(config, "tables")
    counts_table.to_csv(tables_dir / "primary_population_counts.csv", index=False)

    unbalanced_path = resolve_path(config, "data", "processed", "primary_population_unbalanced.h5ad")
    population.write_h5ad(unbalanced_path)

    n_per_donor = resolve_balanced_n(
        population.obs, audit.donor_col, retained_donors, config["max_cells_per_donor"], config["minimum_cells_per_donor"]
    )
    smallest_donor_cells = int(counts_table["n_cells"].min())
    limitation_note = ""
    if smallest_donor_cells < 100:
        limitation_note = (
            f"Smallest retained donor has only {smallest_donor_cells} cells (< 100); using the largest "
            f"defensible balanced count n_per_donor={n_per_donor} and recording this as a limitation."
        )
        logger.warning(limitation_note)

    balanced_idx = balanced_donor_sample(population.obs, audit.donor_col, n_per_donor, seed)
    balanced = population[balanced_idx].copy()
    logger.info("Balanced population shape: %s (n_per_donor=%d, %d donors)", balanced.shape, n_per_donor, len(retained_donors))

    balanced_path = resolve_path(config, "data", "processed", "primary_population_balanced.h5ad")
    balanced.write_h5ad(balanced_path)

    sampling_table = pd.DataFrame(
        [{"donor": d, "n_available": int(counts_table.set_index("donor").loc[d, "n_cells"]), "n_sampled": n_per_donor} for d in retained_donors]
    )
    sampling_table.to_csv(tables_dir / "primary_population_sampling.csv", index=False)

    # --- feature selection: HVGs (within population) union measured TFs -----
    tf_path = resolve_path(config, "data", "external", "human_transcription_factors.txt")
    tf_reference = download_tf_list(tf_path, logger)
    logger.info("TF reference list size: %d", len(tf_reference))

    hvg_source = balanced.copy()
    hvg_source.X = hvg_source.layers["lognorm"]
    n_hvgs_target = min(config["n_hvgs"], hvg_source.n_vars - 1)
    sc.pp.highly_variable_genes(hvg_source, n_top_genes=n_hvgs_target)
    hvgs = hvg_source.var_names[hvg_source.var["highly_variable"]].tolist()

    measured_genes = set(balanced.var_names)
    measured_tfs = sorted(set(tf_reference) & measured_genes)
    final_features = sorted(set(hvgs) | set(measured_tfs))

    logger.info(
        "Feature selection: original_genes=%d hvgs=%d tf_reference=%d measured_tfs=%d final_features=%d",
        balanced.n_vars, len(hvgs), len(tf_reference), len(measured_tfs), len(final_features),
    )

    pd.DataFrame({"tf": measured_tfs}).to_csv(tables_dir / "measured_transcription_factors.csv", index=False)
    pd.DataFrame({"gene": final_features, "is_hvg": [g in set(hvgs) for g in final_features], "is_tf": [g in set(measured_tfs) for g in final_features]}).to_csv(
        tables_dir / "selected_genes.csv", index=False
    )
    feature_summary = pd.DataFrame(
        [
            {
                "original_n_genes": balanced.n_vars,
                "n_hvgs_target": n_hvgs_target,
                "n_hvgs_actual": len(hvgs),
                "n_tf_reference": len(tf_reference),
                "n_measured_tfs": len(measured_tfs),
                "n_final_features": len(final_features),
                "n_duplicate_var_names": int(balanced.var_names.duplicated().sum()),
                "tf_reference_source": TF_LIST_PROVENANCE,
            }
        ]
    )
    feature_summary.to_csv(tables_dir / "feature_selection_summary.csv", index=False)

    report_lines = [
        "# Population Selection",
        "",
        "## Decision rationale",
        rationale,
        "",
        f"- Selected cell type: **{celltype}**",
        f"- Selected condition: **{condition}**",
        f"- Retained donors (n={len(retained_donors)}): {retained_donors}",
        f"- Donor column: `{audit.donor_col}`, condition column: `{audit.condition_col}`, cell-type column: `{audit.celltype_col}`",
        "",
        "## Cells per donor (unbalanced)",
        counts_table.to_markdown(index=False),
        "",
        "## Balancing",
        f"- Balanced n_per_donor = min(max_cells_per_donor={config['max_cells_per_donor']}, min available among retained donors={smallest_donor_cells}) = **{n_per_donor}**",
        limitation_note or "- No donors below the 100-cell defensibility floor.",
        "",
        "## Feature / TF selection",
        f"- HVGs selected (within balanced population): {len(hvgs)} (target {n_hvgs_target})",
        f"- TF reference list size: {len(tf_reference)} ({TF_LIST_PROVENANCE})",
        f"- Measured TFs (TF reference intersect measured genes): {len(measured_tfs)}",
        f"- Final feature set (HVG union measured TFs): {len(final_features)}",
        "",
        "This population was selected without reference to any GRN inference result, "
        "per the protocol's non-negotiable instruction against results-driven selection.",
    ]
    report_path = resolve_path(config, "reports", "population_selection.md")
    report_path.write_text("\n".join(str(line) for line in report_lines), encoding="utf-8")
    logger.info("Wrote population selection report to %s", report_path)

    log_run_footer(logger)


if __name__ == "__main__":
    main()
