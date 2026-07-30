# Population Selection

## Decision rationale
Preferred population viable: cell type 'CD14+ Monocytes' matched against condition 'stim'. 8 of 8 donors have >= 100 cells and were retained (donors below threshold excluded per protocol).

- Selected cell type: **CD14+ Monocytes**
- Selected condition: **stim**
- Retained donors (n=8): ['patient_1015', 'patient_1488', 'patient_1256', 'patient_1016', 'patient_1244', 'patient_101', 'patient_107', 'patient_1039']
- Donor column: `replicate`, condition column: `label`, cell-type column: `cell_type`

## Cells per donor (unbalanced)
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

## Balancing
- Balanced n_per_donor = min(max_cells_per_donor=500, min available among retained donors=164) = **164**
- No donors below the 100-cell defensibility floor.

## Feature / TF selection
- HVGs selected (within balanced population): 1500 (target 1500)
- TF reference list size: 1892 (Aertslab cisTarget resources allTFs_hg38.txt, a curated human transcription-factor list derived from Lambert et al. 2018 'The Human Transcription Factors' (Cell 172:650-665, doi:10.1016/j.cell.2018.01.029), widely used as the TF universe for SCENIC/GRNBoost2-style pipelines. Downloaded fresh at pipeline run time; see references/source_manifest.csv.)
- Measured TFs (TF reference intersect measured genes): 1385
- Final feature set (HVG union measured TFs): 2738

This population was selected without reference to any GRN inference result, per the protocol's non-negotiable instruction against results-driven selection.