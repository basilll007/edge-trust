# trustworthy_grn

**Stable Across Cells, Fragile Across Donors? A Dependence-Aware Stress Test
of Single-Cell Regulatory Edges.**

## 1. Scientific question

Transcription-factor -> target edges inferred by GRNBoost2 can look highly
reproducible when only *cells* are resampled (random subsampling with donors
left mixed together). But cells from the same donor are not independent
biological replicates -- treating them as such is pseudoreplication. This
project tests whether edges that appear stable under naive cell subsampling
remain stable once resampling respects donor identity (leave-one-donor-out
and repeated donor-subset resampling). For each edge `e` we compute:

- `S_algo(e)` -- selection frequency across identical-data, different-seed runs.
- `S_cell(e)` -- selection frequency across donor-stratified random cell-subsample runs.
- `S_rep(e)` -- selection frequency across donor-aware (leave-one-out + donor-subset) runs.
- `Delta(e) = S_cell(e) - S_rep(e)` -- high positive values flag edges that look
  stable under cell subsampling but are fragile once donor identity is respected.
- `T_stab(e) = min(S_cell(e), S_rep(e))` -- joint stability under both resampling schemes.

**Cells from the same donor are never described as independent biological
replicates anywhere in this codebase's outputs.**

## 2. Dataset

Kang et al. (2018) PBMC IFN-beta stimulation dataset, GEO accession
[GSE96583](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583).
Retrieved via `pertpy.data.kang_2018()` (primary route; see
`scripts/01_download_data.py` for fallback routes and
`data/manifests/kang_2018_manifest.json` for exact provenance: download
date, checksum, loader version). 24,673 cells x 15,706 genes, 8 donors,
2 conditions (`ctrl`/`stim`), 8 cell types.

## 3. Environment setup

Python 3.11 was the protocol's preferred interpreter (required by current
Pertpy releases). No 3.11 interpreter was available in the environment this
was built in (only 3.12.4/3.12.10); Python 3.12.4 was used instead and the
deviation is recorded in `reports/environment_report.md`. GRNBoost2/Arboreto
and a Windows long-path packaging issue both required documented
compatibility fixes -- see `logs/environment_repair.log` for the full
investigation and fix (GRNBoost2 itself was never replaced with another
algorithm).

```powershell
# Windows / PowerShell
.\scripts\bootstrap.ps1
```

```bash
# Linux / macOS / Git Bash
bash scripts/bootstrap.sh
```

This creates `.venv`, installs `requirements.in`, freezes the exact
resolved versions to `requirements.lock`, and runs the environment check +
GRNBoost2 synthetic smoke test.

## 4. One-command execution

```powershell
.\scripts\run_all.ps1
```
```bash
bash scripts/run_all.sh
```

Runs all 9 pipeline stages in order, stopping on the first unrecoverable
error while preserving already-completed checkpoints (every stage's outputs
are written before the next stage starts, and most stages skip
already-computed artifacts on re-run).

## 5. Directory structure

```
config/       pilot.yaml / default.yaml -- every seed, threshold, and run count
data/         raw (immutable) / interim / processed / external (TF list) / manifests
references/   sources.bib, source_manifest.csv, methodological_notes.md
src/trustworthy_grn/   reusable library code (config, io, metadata, preprocessing,
                        sampling, grn, stability, evaluation, plotting, manifests)
scripts/      00..08 numbered pipeline stages + bootstrap/run_all launchers
notebooks/    exploratory review only -- not the analysis implementation
tests/        pytest unit tests for metadata/sampling/stability/GRN-schema logic
logs/         timestamped per-run logs + environment_repair.log
results/      baseline/, stability/{algorithmic,cell_subsampling,donor_aware}/, diagnostics/, manifests/
tables/       all CSV summary tables
figures/      qc/, metadata/, baseline/, stability/ (PNG + PDF pairs)
reports/      environment_report, data_audit, population_selection, methodological_research,
              initial_analysis, run_summary, limitations
```

## 6. Configuration

All stochastic and structural choices live in `config/pilot.yaml`
(seeds, donor thresholds, HVG count, run counts per resampling scheme,
`top_k`, evaluation-k grid) with narrative defaults in `config/default.yaml`.
Nothing in `src/` or `scripts/` hard-codes a seed or threshold outside these
files. See inline comments in `config/pilot.yaml` for what each value
controls.

## 7. Reproduction instructions

1. Run `scripts/bootstrap.ps1` / `bootstrap.sh` once.
2. Run `scripts/run_all.ps1` / `run_all.sh`.
3. Inspect `reports/run_summary.md` for what ran, what was repaired, and the
   headline numerical results.

Every script is independently re-runnable; most skip already-computed
per-run artifacts (e.g. individual stability runs under
`results/stability/*/run_*.parquet`) so a partial failure does not force a
full recomputation.

## 8. Expected outputs

- `data/processed/kang_2018_processed.h5ad`, `primary_population_{unbalanced,balanced}.h5ad`
- `results/baseline/grnboost2_baseline.{parquet,csv.gz}`
- `results/stability/edge_stability.{parquet,csv.gz}` plus every individual run's edge set
- `tables/stability_summary.csv`, `tables/high_delta_edges.csv`, `tables/high_joint_stability_edges.csv`
- Figures under `figures/{qc,metadata,baseline,stability}/` as PNG+PDF pairs
- `results/manifests/run_manifest.json` -- checksum + provenance for every artifact

## 9. Interpretation cautions

- GRNBoost2 importance is **unsigned** and **not a causal effect size** --
  never interpreted as activation/repression or as mechanism.
- `S_cell` measures stability under **cell subsampling with donors kept
  mixed**, not donor generalization. Only `S_rep` (and by extension
  `T_stab`) speaks to donor generalization.
- A high-`Delta` edge (`S_cell` high, `S_rep` low) is flagged as
  **pseudoreplication-sensitive / donor-fragile**, never declared "false."
- CollecTRI annotations (`supported` / `not_found_in_reference` /
  `unevaluable`) are exploratory only and never folded into `T_stab`.
  Absence from CollecTRI is not evidence an edge is false (see
  `reports/methodological_research.md`, item 8).
- UMAP plots are visualization only and are never used as evidence for or
  against a regulatory edge.
- With only 8 donors, and leave-one-donor-out folds overlapping in 6 of 8
  donors pairwise, `S_rep` estimates should be read descriptively, not as
  independent-sample confidence intervals (see `reports/limitations.md`).

## 10. Citation

If you use this pipeline or its outputs, cite the underlying dataset and
method papers in `references/sources.bib`, in particular:
Kang et al. 2018 (Nat. Biotechnol., doi:10.1038/nbt.4042) for the dataset,
and Moerman et al. 2019 (Bioinformatics, doi:10.1093/bioinformatics/bty916)
for GRNBoost2/Arboreto.
