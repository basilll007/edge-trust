# Run Summary

## Exact commands executed (in order)

```
python -m venv .venv
.venv/Scripts/python.exe -m pip install --upgrade pip setuptools wheel
.venv/Scripts/python.exe -m pip install anndata scanpy pertpy numpy pandas scipy scikit-learn \
    statsmodels matplotlib pyarrow pyyaml requests tqdm networkx dask distributed decoupler \
    omnipath pytest ruff jupyter ipykernel psutil          # partial failure, see "Failed and repaired stages"
.venv/Scripts/python.exe -m pip install orbax-checkpoint==0.6.4
.venv/Scripts/python.exe -m pip install -c logs/pip_constraints.txt pertpy decoupler omnipath \
    jupyter ipykernel pytest ruff scikit-learn statsmodels matplotlib pyarrow pyyaml requests \
    tqdm networkx dask distributed numpy pandas scipy anndata scanpy
.venv/Scripts/python.exe -m pip install psutil arboreto  # PyPI arboreto incompatible, see below
.venv/Scripts/python.exe -m pip install "git+https://github.com/aertslab/arboreto.git"  # identical to PyPI, no fix upstream
.venv/Scripts/python.exe -m pip install tabulate
.venv/Scripts/python.exe -m pip freeze > requirements.lock
.venv/Scripts/python.exe scripts/00_environment_check.py
.venv/Scripts/python.exe scripts/01_download_data.py
.venv/Scripts/python.exe scripts/02_audit_metadata.py
.venv/Scripts/python.exe scripts/03_preprocess.py
.venv/Scripts/python.exe scripts/04_select_population.py
.venv/Scripts/python.exe scripts/05_baseline_grn.py
.venv/Scripts/python.exe scripts/06_pilot_stability.py    # failed once, fixed, re-run (resumed from cache)
.venv/Scripts/python.exe scripts/07_summarize_results.py
.venv/Scripts/python.exe scripts/08_build_manifest.py
.venv/Scripts/python.exe -m pytest tests/ -v
.venv/Scripts/python.exe -m ruff check .  --fix
```

## Successful stages

All 9 numbered pipeline stages (`00`-`08`) completed successfully in the end.
28 unit tests -> 31 after a bugfix regression test was added, all passing;
`ruff check .` reports no remaining issues.

## Failed and repaired stages (full detail in `logs/environment_repair.log`)

1. **`pip install` for the full stack failed** with a Windows long-path
   `OSError` while installing `orbax-checkpoint` (a transitive dependency of
   `pertpy` via `flax`). Root cause: `orbax-checkpoint`'s newer releases ship
   deeply nested test-fixture directories that exceed Windows' 260-character
   `MAX_PATH`. Repair: pinned `orbax-checkpoint==0.6.4` (predates the
   offending fixture tree) via a constraints file
   (`logs/pip_constraints.txt`), then re-ran the install. No admin/registry
   changes were made.
2. **GRNBoost2 (Arboreto) raised `TypeError: Server.__init__() got an
   unexpected keyword argument 'diagnostics_port'`** the first time it was
   invoked, because Arboreto 0.1.6 (2018, both on PyPI and at the tip of the
   official GitHub repo -- confirmed identical, no newer release exists)
   calls `LocalCluster(diagnostics_port=None)` internally whenever it is not
   given an explicit `Client`. That kwarg was removed from modern
   `distributed` (2026.7.1, required by the rest of the stack). Repair:
   `trustworthy_grn.grn.run_grnboost2()` now always constructs and passes an
   explicit `distributed.Client` (Arboreto's own documented "explicit
   client" mode), never triggering the broken default path. GRNBoost2 was
   never replaced with another algorithm. Verified via the synthetic smoke
   test (`results/diagnostics/grnboost2_smoke_test.csv`) and by every
   subsequent real GRN run in this project.
3. **`pandas.DataFrame.to_markdown()` failed** (`tabulate` not installed) --
   fixed by adding `tabulate` to `requirements.in` / the venv.
4. **First full run of `06_pilot_stability.py` crashed** partway through the
   donor-aware stage with `ValueError: Smallest retained donor has 0 cells,
   below minimum 100`. Root cause: `trustworthy_grn.sampling.cells_per_donor`
   called `Series.value_counts()` directly on a pandas categorical donor
   column; after subsetting to a leave-one-donor-out fold's retained donors,
   the excluded donor's category label was still present in the dtype, and
   `value_counts()` reports *all* categories (including ones with zero rows
   present) by default -- so the held-out donor appeared as "present with 0
   cells" and tripped the minimum-cell-count check. Repair: `cells_per_donor`
   now calls `.cat.remove_unused_categories()` before counting; two
   regression tests were added
   (`test_cells_per_donor_ignores_unused_categories_after_subsetting`,
   `test_resolve_balanced_n_handles_leftover_categorical_donor`,
   `test_balanced_donor_sample_handles_leftover_categorical_donor`). The
   script is restartable and skips already-computed per-run parquet files,
   so re-running it after the fix resumed directly at the point of failure
   (all 5 algorithmic + 10 cell-subsampling runs were reused from disk; only
   the 8 leave-one-donor-out folds and 20 donor-subset runs were computed
   fresh).
5. `CommClosedError` tracebacks appear in the stability logs at the very end
   of the run and after the cell-subsampling stage -- these are benign Dask
   scheduler/worker shutdown races (logged at the moment `client.close()` /
   `cluster.close()` tear down active TCP connections) and did not affect
   any computed result; they are visually distinguishable from the real
   failure (item 4 above) by the absence of any exception raised inside
   `06_pilot_stability.py`'s own code.

## Runtime and environment

- Host: Windows 11, AMD64, 32 logical CPUs, ~31 GB RAM.
- Python 3.12.4 in a `venv` (3.11 unavailable; see `reports/environment_report.md`).
- `max_dask_workers` raised from an initial 4 to 12 after the baseline run
  (319s at 4 workers) showed the full 43-run stability design would take
  ~3.5-4h; at 12 workers, runs averaged ~165-210s each.
- Total wall-clock for `06_pilot_stability.py` across both the initial
  (partial) run and the fixed re-run: baseline ~5.5 min + stability stage
  ~94 min (43 GRNBoost2 runs) + aggregation ~2 min.

## Main artifacts

- `data/raw/kang_2018_original.h5ad` (118 MB, unmodified download; checksum in `data/manifests/kang_2018_manifest.json`)
- `data/processed/kang_2018_processed.h5ad`, `primary_population_{unbalanced,balanced}.h5ad`
- `results/baseline/grnboost2_baseline.{parquet,csv.gz}` (155,477 edges)
- `results/stability/{algorithmic,cell_subsampling,donor_aware}/*.parquet` (43 individual run files)
- `results/stability/edge_stability.{parquet,csv.gz}` (62,494 unique edges evaluated at top_k=5000)
- `tables/stability_summary.csv`, `tables/high_delta_edges.csv`, `tables/high_joint_stability_edges.csv`
- `figures/{qc,metadata,baseline,stability}/*.{png,pdf}`
- `results/manifests/run_manifest.json` (113 checksummed artifacts)
- `requirements.lock`, `logs/environment_repair.log`, `logs/*.log` (one per script run)

## Main numerical results

At the pilot `top_k=5000`:

| quantity | value |
|---|---|
| Unique candidate edges evaluated | 62,494 |
| Edges with S_cell >= 0.5 | 2,916 |
| Edges with S_rep >= 0.5 | **492** (~6x fewer than S_cell >= 0.5) |
| Edges with S_algo >= 0.8 | 1,919 |
| Edges with Delta >= 0.3 (donor-fragile candidates) | 2,585 |
| Edges with T_stab >= 0.5 (jointly stable) | 342 |

Illustrative top-`Delta` edge: **NFATC2 -> MTHFD1** (`S_algo=0.60`,
`S_cell=1.00`, `S_rep=0.036`, `Delta=0.96`) -- selected in *every*
cell-subsampling run but in only 1 of 28 donor-aware runs. This is the
textbook pseudoreplication signature the pilot was designed to surface:
apparently perfect cell-subsampling stability that collapses almost
completely once donor identity is respected.

Illustrative top-`T_stab` edges: several `RPS4X -> RPL*` ribosomal-protein
pairs (biologically expected co-expression among highly-expressed
housekeeping transcripts) and **HES4 -> ISG15** (`S_algo=1.00, S_cell=1.00,
S_rep=1.00, T_stab=1.00`) -- ISG15 is a canonical interferon-stimulated
gene, so a fully donor-robust regulatory link recovered in an IFN-beta
stimulation dataset is biologically plausible, though this remains an
expression-based association, not a validated causal claim (see
`reports/limitations.md`).

## Did the pilot hypothesis receive preliminary support?

**Yes, preliminarily.** The roughly 6-fold drop between the number of edges
passing an `S_cell >= 0.5` bar (2,916) versus an `S_rep >= 0.5` bar (492),
together with 2,585 edges showing `Delta >= 0.3`, is consistent with the
hypothesis that a nontrivial fraction of GRNBoost2 edges that look stable
under naive cell resampling are substantially more fragile once resampling
respects donor identity. This is preliminary evidence from a single pilot
population (8 donors, one cell type, one condition, pilot-scale run counts)
and should not be read as a general, validated claim about GRNBoost2 or
about single-cell GRN inference at large -- see `reports/limitations.md`
for the specific reasons (small donor count, overlapping/dependent
resampling folds, Monte Carlo noise in selection-frequency estimates at
this run-count scale). The result is best read as: **the stress test worked
as designed and surfaced a real, non-trivial gap between the two stability
notions in real data**, which is exactly the kind of signal that would
justify scaling this design up.

Where evidence is inconclusive: the pilot cannot distinguish "biologically
real but donor-heterogeneous regulation" from "GRNBoost2 noise that happens
to be donor-correlated" for any *individual* high-Delta edge -- that
requires either more donors, external replication, or the confirmatory
CollecTRI-enrichment follow-up described in `reports/methodological_research.md`.
