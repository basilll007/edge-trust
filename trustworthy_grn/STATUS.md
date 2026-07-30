# STATUS

Last updated: 2026-07-30 (second pass -- S_cell correctness fix + held-out
biological-recovery evaluation stage added and completed).

## Completed

- [x] Project directory created (`trustworthy_grn/` full structure per spec).
- [x] `.venv` created (Python 3.12.4 -- 3.11 unavailable; deviation documented in `reports/environment_report.md`).
- [x] Dependencies installed (`requirements.lock`); Windows long-path packaging issue and GRNBoost2/Dask incompatibility both diagnosed and repaired without algorithm substitution (`logs/environment_repair.log`).
- [x] GRNBoost2 synthetic smoke test passed (`results/diagnostics/grnboost2_smoke_test.csv`).
- [x] Kang 2018 dataset downloaded via `pertpy.data.kang_2018()` (primary route succeeded; no fallback needed).
- [x] Original data preserved unmodified (`data/raw/kang_2018_original.h5ad`).
- [x] Dataset checksum recorded (`data/manifests/kang_2018_manifest.json`).
- [x] Metadata audited programmatically (`reports/data_audit.md`, `tables/obs_columns.csv`, etc.).
- [x] Cell counts summarized (by donor / condition / cell type / triple cross-tab).
- [x] Primary population selected transparently: preferred population (IFN-beta-stimulated CD14+ monocytes, all 8 donors) was viable and used -- no fallback needed (`reports/population_selection.md`).
- [x] Donor-balanced subset created (164 cells/donor x 8 donors = 1312 cells).
- [x] Preprocessing completed without double normalization (raw counts preserved in `layers['counts']`, single `normalize_total`+`log1p` pass in `layers['lognorm']`).
- [x] TF and feature lists documented (1500 HVGs + 1385 measured TFs -> 2738 final features; `tables/feature_selection_summary.csv`).
- [x] Baseline GRNBoost2 network generated (155,477 edges after self-loop removal; `results/baseline/`).
- [x] Pilot algorithmic stability (5 seeds), cell-subsampling stability (10 runs, **donor-agnostic pooled sampling -- see correctness-gate fix below**), and donor-aware stability (8 leave-one-donor-out + 20 donor-subset runs = 28 runs) all completed -- 43 individual GRNBoost2 runs total.
- [x] Edge-level stability table generated: `results/stability/edge_stability.{parquet,csv.gz}` -- 62,508 unique edges evaluated at pilot `top_k=5000`.
- [x] Required QC/metadata/baseline/stability figures saved as PNG and PDF (`figures/`).
- [x] Required tables saved (`tables/stability_summary.csv`, `tables/high_delta_edges.csv`, `tables/high_joint_stability_edges.csv`, plus all dataset/population/feature/baseline tables).
- [x] **Held-out biological-recovery evaluation completed** (`scripts/09_held_out_evaluation.py`): 4 selection strategies (naive importance, S_cell, S_rep, T_stab) compared at matched `k in {500,1000,2500,5000}` against CollecTRI and KnockTF, each against its own 200-replicate degree-preserving null. `results/evaluation/edge_support.parquet`, `tables/selection_comparison.csv`, `tables/enrichment_null_summary.csv` (+ KnockTF supplementary variants), `figures/evaluation/precision_vs_k.{png,pdf}` (+ supplementary).
- [x] Tests executed (`pytest`: 44/44 passed -- includes 3 categorical-donor-bugfix regressions, 10 held-out-evaluation-module tests, and 3 pooled-cell-subsample correctness-gate regressions; see `logs/pytest_output.log`).
- [x] Linting executed (`ruff check .`: all checks passed after auto-fix).
- [x] Package lock file saved (`requirements.lock`).
- [x] Logs saved (`logs/`, one timestamped file per script run + `environment_repair.log`).
- [x] Literature and methodology notes saved (`reports/methodological_research.md`, `references/`), extended with CollecTRI/KnockTF taxonomy and the implemented degree-preserving null design.
- [x] Final manifest generated (`results/manifests/run_manifest.json`).
- [x] README completed (updated for the `S_cell` correctness fix and the new stage 09).
- [x] STATUS.md (this file).
- [x] Final terminal summary printed (see `reports/run_summary.md`).

## Known deviations from the literal protocol (all documented in place)

1. Python 3.12.4 used instead of 3.11 (no 3.11 interpreter available; see `reports/environment_report.md`).
2. `orbax-checkpoint` pinned to 0.6.4 (below the resolver's default pick) to avoid a Windows long-path packaging failure in newer releases; see `logs/environment_repair.log`.
3. GRNBoost2/Arboreto is always invoked with an explicitly-constructed `distributed.Client` (never Arboreto's own default `'local'` path), because that default path calls a `LocalCluster` keyword argument (`diagnostics_port`) removed from modern `distributed`. No algorithm substitution occurred -- this is Arboreto's own documented "explicit client" mode. See `logs/environment_repair.log`.
4. `max_dask_workers` raised from an initial 4 to 12 (of 32 available cores, 2GB memory_limit each) after the baseline run's measured per-run cost (~5.3 min) showed that the full 43-run pilot stability design would take on the order of 3-4 hours at 4 workers; 12 workers reduced this to ~94 minutes. This did not change any run counts, seeds, or the fixed feature/TF universe -- only parallelism within each run.
5. Held-out evaluation's degree-preserving null uses 200 replicates per (strategy, k), not the protocol-mentioned default of 1000, based on an empirical timing benchmark on the real candidate universe (documented in `config/pilot.yaml` and `reports/run_summary.md`).

## Bugs found and fixed during execution

1. `trustworthy_grn.sampling.cells_per_donor` called `Series.value_counts()`
   directly on a pandas categorical donor column, causing spurious
   `ValueError: Smallest retained donor has 0 cells` failures in
   leave-one-donor-out folds. Fixed by removing unused categories before
   counting; 3 regression tests added.
2. **Correctness gate:** `S_cell` was implemented as donor-*stratified*
   subsampling (equal fraction forced per donor every run), which cannot
   isolate the pseudoreplication effect `Delta = S_cell - S_rep` is meant
   to measure. Fixed by adding `pooled_cell_subsample()` (donor-agnostic,
   simple random draw from the pooled population) and switching the
   cell-subsampling stage to use it; the 10 affected run files were deleted
   and recomputed (algorithmic and donor-aware runs, unaffected, were
   reused from cache). 3 regression tests added. Full detail in
   `reports/run_summary.md`.
3. The degree-preserving null's first implementation achieved under 5% of
   its target swap count due to a low-yield random-pair proposal against a
   sparse candidate universe; rewritten to propose from each TF's actual
   candidate targets, raising achieved swap fractions to 54-100%. Full
   detail in `reports/run_summary.md` and `reports/limitations.md`, item 11.

## Headline results (see `reports/run_summary.md` for full detail)

- **Stability pilot:** supported -- `S_rep >= 0.5` is met by 6x fewer edges
  than `S_cell >= 0.5` (492 vs. 2,943), consistent with donor-fragile
  edges being masked by naive cell-subsampling stability.
- **Held-out biological-recovery evaluation:** null-consistent -- no
  selection strategy (including T_stab) was statistically distinguishable
  from its degree-preserving null against CollecTRI or KnockTF at this
  pilot's scale (smallest empirical p-value 0.060, CollecTRI, naive
  importance at k=1000). T_stab's raw precision is at or above naive
  importance's at most k values (up to 2.2x at k=500) but this is not
  statistically separable from chance at 200 null replicates -- reported
  plainly as a null result, not reframed as a positive finding.

## Not yet attempted / out of scope for this pilot

- Scaling stability run counts and null-replicate counts beyond the pilot budget.
- Extending beyond CD14+ monocytes / stimulated condition.
- A formal head-to-head statistical test between selection strategies (the
  current design tests each strategy against its own null only).
