# Data Audit

Dataset shape: 24673 cells x 15706 genes

## Detected metadata columns
- donor_col: `replicate`
- condition_col: `label`
- celltype_col: `cell_type`
- batch_col: `None`
- qc_cols detected: []

## Expression matrix diagnostics (adata.X)
- Numerically inferred state: **raw_counts**
- integer-like: True, min=0.000, max=1668.000
- has adata.raw: False
- existing layers: [None]

## Cell counts by donor
| replicate    |   n_cells |
|:-------------|----------:|
| patient_1015 |      5090 |
| patient_1488 |      4580 |
| patient_1256 |      4134 |
| patient_1016 |      3358 |
| patient_1244 |      3343 |
| patient_101  |      2024 |
| patient_1039 |      1102 |
| patient_107  |      1042 |

## Cell counts by condition
| label   |   n_cells |
|:--------|----------:|
| stim    |     12358 |
| ctrl    |     12315 |

## Cell counts by cell type
| cell_type         |   n_cells |
|:------------------|----------:|
| CD4 T cells       |     11238 |
| CD14+ Monocytes   |      5697 |
| B cells           |      2651 |
| NK cells          |      1716 |
| CD8 T cells       |      1621 |
| FCGR3A+ Monocytes |      1089 |
| Dendritic cells   |       529 |
| Megakaryocytes    |       132 |

See `tables/cell_counts_by_donor_condition_celltype.csv` for the full cross-tabulation used in population selection (script 04).