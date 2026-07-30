# STATUS

Last updated: 2026-07-30 (first end-to-end pipeline execution -- complete).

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
- [x] Pilot algorithmic stability (5 seeds), cell-subsampling stability (10 runs), and donor-aware stability (8 leave-one-donor-out + 20 donor-subset runs = 28 runs) all completed -- 43 individual GRNBoost2 runs total. See `logs/06_pilot_stability_stdout_retry.log`.
- [x] Edge-level stability table generated: `results/stability/edge_stability.{parquet,csv.gz}` -- 62,494 unique edges evaluated at pilot `top_k=5000`.
- [x] Required QC/metadata/baseline/stability figures saved as PNG and PDF (`figures/`).
- [x] Required tables saved (`tables/stability_summary.csv`, `tables/high_delta_edges.csv`, `tables/high_joint_stability_edges.csv`, plus all dataset/population/feature/baseline tables).
- [x] Tests executed (`pytest`: 31/31 passed, including 3 regression tests added after a real bug was found; see `logs/pytest_output.log`).
- [x] Linting executed (`ruff check .`: all checks passed after auto-fix).
- [x] Package lock file saved (`requirements.lock`).
- [x] Logs saved (`logs/`, one timestamped file per script run + `environment_repair.log`).
- [x] Literature and methodology notes saved (`reports/methodological_research.md`, `references/`).
- [x] Final manifest generated (`results/manifests/run_manifest.json`, 113 checksummed artifacts).
- [x] README completed.
- [x] STATUS.md (this file).
- [x] Final terminal summary printed (see end of the session transcript / `reports/run_summary.md`).

## Known deviations from the literal protocol (all documented in place)

1. Python 3.12.4 used instead of 3.11 (no 3.11 interpreter available; see `reports/environment_report.md`).
2. `orbax-checkpoint` pinned to 0.6.4 (below the resolver's default pick) to avoid a Windows long-path packaging failure in newer releases; see `logs/environment_repair.log`.
3. GRNBoost2/Arboreto is always invoked with an explicitly-constructed `distributed.Client` (never Arboreto's own default `'local'` path), because that default path calls a `LocalCluster` keyword argument (`diagnostics_port`) removed from modern `distributed`. No algorithm substitution occurred -- this is Arboreto's own documented "explicit client" mode. See `logs/environment_repair.log`.
4. `max_dask_workers` raised from an initial 4 to 12 (of 32 available cores, 2GB memory_limit each) after the baseline run's measured per-run cost (~5.3 min) showed that the full 43-run pilot stability design would take on the order of 3-4 hours at 4 workers; 12 workers reduced this to ~94 minutes. This did not change any run counts, seeds, or the fixed feature/TF universe -- only parallelism within each run.

## Bug found and fixed during execution

`trustworthy_grn.sampling.cells_per_donor` called `Series.value_counts()`
directly on a pandas categorical donor column. After subsetting to a
leave-one-donor-out fold, the excluded donor's category label was still
present in the dtype, and `value_counts()` reports all categories
(including ones with zero rows) by default -- causing every donor-aware run
to spuriously fail with `ValueError: Smallest retained donor has 0 cells`.
Fixed by removing unused categories before counting; 3 regression tests
added. The pilot stability script is restartable and resumed from cached
per-run results after the fix, so no algorithmic/cell-subsampling work was
lost. Full detail in `logs/environment_repair.log` and `reports/run_summary.md`.

## Not yet attempted / out of scope for this pilot

- Scaling stability run counts beyond the pilot budget.
- A pre-registered, degree-preserving-null CollecTRI enrichment test (recommended as the next experiment; see `reports/methodological_research.md`, item 10, and `reports/limitations.md`).
- Extending beyond CD14+ monocytes / stimulated condition.
