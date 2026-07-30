# Initial Analysis

## Dataset
| field              | value      |
|:-------------------|:-----------|
| n_obs              | 24673      |
| n_vars             | 15706      |
| X_expression_state | raw_counts |
| X_is_integer_like  | True       |
| has_raw_layer      | False      |
| layers             | nan        |
| donor_col          | replicate  |
| condition_col      | label      |
| celltype_col       | cell_type  |
| batch_col          | nan        |
| n_donors           | 8          |
| n_conditions       | 2          |
| n_celltypes        | 8          |

## Primary population (cells per donor, unbalanced)
| donor        |   n_cells |
|:-------------|----------:|
| patient_1015 |       718 |
| patient_1488 |       393 |
| patient_1256 |       387 |
| patient_1016 |       355 |
| patient_1244 |       300 |
| patient_101  |       269 |
| patient_107  |       179 |
| patient_1039 |       164 |

## Preprocessing
QC filtering, mitochondrial-percentage computation (where MT genes were present), and a single normalize_total + log1p pass were applied; raw counts were preserved in `layers['counts']` where derivable. See `reports/data_audit.md` for expression-state diagnostics and `figures/qc/` for QC plots.

## Feature selection
|   original_n_genes |   n_hvgs_target |   n_hvgs_actual |   n_tf_reference |   n_measured_tfs |   n_final_features |   n_duplicate_var_names | tf_reference_source                                                                                                                                                                                                                                                                                                                                            |
|-------------------:|----------------:|----------------:|-----------------:|-----------------:|-------------------:|------------------------:|:---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
|              15701 |            1500 |            1500 |             1892 |             1385 |               2738 |                       0 | Aertslab cisTarget resources allTFs_hg38.txt, a curated human transcription-factor list derived from Lambert et al. 2018 'The Human Transcription Factors' (Cell 172:650-665, doi:10.1016/j.cell.2018.01.029), widely used as the TF universe for SCENIC/GRNBoost2-style pipelines. Downloaded fresh at pipeline run time; see references/source_manifest.csv. |

## Baseline GRN
|   n_cells |   n_genes |   n_tfs |   n_edges_raw |   n_edges_after_selfloop_removal |   runtime_seconds |   seed |   n_workers |
|----------:|----------:|--------:|--------------:|---------------------------------:|------------------:|-------:|------------:|
|      1312 |      2738 |    1385 |        155477 |                           155477 |           318.908 |    493 |           4 |

## Pilot stability summary (by top-k)
|    k |   n_edges_union |   median_S_algo |   median_S_cell |   median_S_rep |   median_Delta |   median_T_stab |   n_high_delta_edges_delta_ge_0.3 |   n_high_joint_stability_edges_tstab_ge_0.5 |
|-----:|----------------:|----------------:|----------------:|---------------:|---------------:|----------------:|----------------------------------:|--------------------------------------------:|
|  500 |            9590 |               0 |               0 |      0.0357143 |     -0.0357143 |               0 |                               143 |                                          14 |
| 1000 |           16928 |               0 |               0 |      0.0357143 |     -0.0357143 |               0 |                               372 |                                          27 |
| 2500 |           35628 |               0 |               0 |      0.0357143 |     -0.0357143 |               0 |                              1130 |                                         119 |
| 5000 |           62508 |               0 |               0 |      0.0357143 |     -0.0357143 |               0 |                              2525 |                                         372 |

## High-Delta (S_cell >> S_rep) edges: pseudoreplication-sensitive / donor-fragile candidates
2525 edges found with Delta >= 0.3 at the pilot top_k. These edges LOOK stable under naive cell resampling but are fragile once donor identity is respected -- they are flagged as donor-fragile, NOT declared false.

## Major observations
- See `figures/stability/s_cell_vs_s_rep.png` for the primary diagnostic scatter.
- Cell-subsampling stability (S_cell) is expected to run higher than donor-aware stability (S_rep) for edges driven by a small number of donors, because cell-level subsampling cannot detect donor-level dependence (pseudoreplication).

## Warnings and limitations
See `reports/limitations.md` for the full discussion (donor count, overlapping LOO folds, expression-based vs. causal inference, GRNBoost2 stochasticity, feature-selection dependence, cell-state restriction, unequal cell recovery, database coverage bias, pilot-sized resampling).

## Next recommended experiment
Scale the donor-aware and cell-subsampling run counts beyond the pilot budget, extend to additional cell types/conditions to test generality, and add a held-out CollecTRI-based enrichment test with a properly permuted null (see `reports/methodological_research.md`) as a confirmatory (not exploratory) analysis on a pre-registered edge subset.