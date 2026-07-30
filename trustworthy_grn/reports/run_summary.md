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
.venv/Scripts/python.exe scripts/06_pilot_stability.py    # failed once (categorical-donor bug), fixed, re-run
.venv/Scripts/python.exe scripts/07_summarize_results.py
.venv/Scripts/python.exe scripts/08_build_manifest.py
.venv/Scripts/python.exe -m pytest tests/ -v
.venv/Scripts/python.exe -m ruff check .  --fix
# --- correctness-gate fix + new held-out evaluation stage (second pass) ---
# (edited src/trustworthy_grn/sampling.py to add pooled_cell_subsample; see
#  "Correctness gate" below) then invalidated and re-ran the cell-subsampling
#  stage only (algorithmic + donor-aware runs were reused from cache):
.venv/Scripts/python.exe scripts/06_pilot_stability.py    # resumed from cache, recomputed 10 cell-subsample runs
.venv/Scripts/python.exe scripts/07_summarize_results.py  # regenerated figures/initial_analysis.md with corrected S_cell
.venv/Scripts/python.exe scripts/09_held_out_evaluation.py
.venv/Scripts/python.exe scripts/08_build_manifest.py
.venv/Scripts/python.exe -m pytest tests/ -v
.venv/Scripts/python.exe -m ruff check .  --fix
```

## Successful stages

All 10 numbered pipeline stages (`00`-`09`) completed successfully in the
end. 44 unit tests passing (28 initial -> 31 after the categorical-donor
bugfix -> 41 after adding held-out-evaluation module tests -> 44 total once
the pooled-cell-subsample correctness-gate regression tests were added);
`ruff check .` reports no remaining issues.

## Correctness gate: S_cell must be donor-agnostic, not donor-stratified

Before building the held-out evaluation stage, the README's own definition
of `S_cell` was checked against what the code actually did, because the
README stated it two different ways in two places (section 1: "donor-
stratified"; section 9: "donors kept mixed" -- ambiguous). Inspection of
`trustworthy_grn.sampling.stratified_cell_subsample` (the function actually
used by `scripts/06_pilot_stability.py`'s cell-subsampling stage) confirmed
it forced an *identical* per-donor retention fraction on every run --
donor identity was fully respected in the sampling, just not used to
resample donors as units. That is not what `Delta = S_cell - S_rep` needs
to mean pseudoreplication: `S_cell` must reflect the *naive* practice of
pooling every donor's cells together and subsampling without regard to
donor identity, so a dominant donor's cells can by chance be over- or
under-represented in any given draw -- otherwise `S_cell` cannot isolate
"failure to respect donor identity" as the thing `Delta` measures.

**Fix:** added `trustworthy_grn.sampling.pooled_cell_subsample()` (a single
simple random draw from the whole pooled cell population, donor column
never consulted) and switched `06_pilot_stability.py`'s cell-subsampling
stage to use it; `stratified_cell_subsample` was kept as a tested utility
and explicitly documented as *not* used for `S_cell`. The 10 existing
cell-subsampling run files (produced under the old, incorrect stratified
scheme) were deleted and recomputed; the 5 algorithmic and 28 donor-aware
runs were unaffected and reused from cache (the pilot's restartable design
paid off here). README sections 1 and 9, `config/pilot.yaml`'s inline
comment, and `src/trustworthy_grn/stability.py`'s module docstring were all
updated to the single, correct definition. Regression tests were added
(`test_pooled_cell_subsample_ignores_donor_identity`,
`test_pooled_cell_subsample_total_size_and_determinism`,
`test_pooled_cell_subsample_rejects_bad_fraction`).

**Effect on results:** small and directionally sensible, not a large swing
-- see "Main numerical results" below for the before/after numbers. This is
expected: the balanced population already has fairly even per-donor cell
counts (164/donor), so pooled vs. stratified sampling at 80% mostly differ
in the *variance* of per-donor representation across runs, not its mean.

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
   now calls `.cat.remove_unused_categories()` before counting; regression
   tests were added. The script is restartable and skips already-computed
   per-run parquet files, so re-running it after the fix resumed directly at
   the point of failure.
5. `CommClosedError` tracebacks appear in the stability logs at the end of
   every run and after each resampling stage -- these are benign Dask
   scheduler/worker shutdown races (logged at the moment `client.close()` /
   `cluster.close()` tear down active TCP connections) and did not affect
   any computed result; they are visually distinguishable from a real
   failure by the absence of any exception raised inside the project's own
   code.
6. **The S_cell donor-stratification bug** described above under
   "Correctness gate" -- not a crash, but a methodological correctness
   issue caught by inspection before it could quietly undermine the
   headline `Delta` interpretation.
7. **The degree-preserving null's first implementation was far too slow to
   be usable.** A naive proposal ("pick two random edges from the selected
   network, check if swapping them stays within the baseline candidate
   universe") achieved under 5% of its target swap count even at a
   300x-per-edge attempt budget, because the baseline candidate universe
   (155,477 pairs over 1385 TFs x up to 2737 targets, ~4% density) makes a
   uniformly-proposed replacement pair valid only a few percent of the
   time, and *both* proposed edges must be valid simultaneously. Repair:
   rewrote the proposal step to draw the replacement target from the TF's
   *actual* candidate targets (precomputed once as a TF->targets adjacency
   from the candidate universe), which guarantees half of the validity
   check by construction. This raised achieved swap fractions from ~3% to
   54-100% (worst at k=500, full mixing at k>=2500) at 0.2-3.3s per null
   network -- see `tables/enrichment_null_summary.csv`'s
   `mean_swap_success_fraction` column and `reports/limitations.md`, item 11.

## Runtime and environment

- Host: Windows 11, AMD64, 32 logical CPUs, ~31 GB RAM.
- Python 3.12.4 in a `venv` (3.11 unavailable; see `reports/environment_report.md`).
- `max_dask_workers` raised from an initial 4 to 12 after the baseline run
  (319s at 4 workers) showed the full 43-run stability design would take
  ~3.5-4h; at 12 workers, runs averaged ~165-210s each.
- `06_pilot_stability.py` total wall-clock across its initial run and the
  S_cell-fix re-run: baseline ~5.5 min + stability stage ~94 min (initial,
  43 GRNBoost2 runs) + ~33 min (re-run, 10 cell-subsample runs recomputed,
  rest reused from cache) + aggregation ~2 min each time.
- `09_held_out_evaluation.py`: ~68 min wall-clock (16 strategy x k
  combinations x 200 null replicates x 2 references; CollecTRI and KnockTF
  downloads together took under 15s).

## Main artifacts

- `data/raw/kang_2018_original.h5ad` (118 MB, unmodified download; checksum in `data/manifests/kang_2018_manifest.json`)
- `data/processed/kang_2018_processed.h5ad`, `primary_population_{unbalanced,balanced}.h5ad`
- `data/external/collectri_human.csv` + `data/manifests/collectri_manifest.json`
- `data/external/knocktf_edges.csv` + `data/manifests/knocktf_manifest.json`
- `results/baseline/grnboost2_baseline.{parquet,csv.gz}` (155,477 edges)
- `results/stability/{algorithmic,cell_subsampling,donor_aware}/*.parquet` (43 individual run files)
- `results/stability/edge_stability.{parquet,csv.gz}` (62,508 unique edges evaluated at top_k=5000)
- `results/evaluation/edge_support.parquet` (9,514 unique edges tagged against CollecTRI + KnockTF)
- `tables/stability_summary.csv`, `tables/high_delta_edges.csv`, `tables/high_joint_stability_edges.csv`
- `tables/selection_comparison.csv`, `tables/enrichment_null_summary.csv`
  (+ `*_knocktf_supplementary.csv` variants)
- `figures/{qc,metadata,baseline,stability,evaluation}/*.{png,pdf}`
- `results/manifests/run_manifest.json` (checksummed artifacts)
- `requirements.lock`, `logs/environment_repair.log`, `logs/*.log` (one per script run)

## Main numerical results: pilot stability

At the pilot `top_k=5000`, after the S_cell correctness fix (before-fix
values in parentheses where they differ):

| quantity | value |
|---|---|
| Unique candidate edges evaluated | 62,508 (was 62,494) |
| Edges with S_cell >= 0.5 | 2,943 (was 2,916) |
| Edges with S_rep >= 0.5 | **492** (unchanged -- S_rep does not depend on the cell-subsampling scheme) |
| Edges with S_algo >= 0.8 | 1,919 (unchanged) |
| Edges with Delta >= 0.3 (donor-fragile candidates) | 2,525 (was 2,585) |
| Edges with T_stab >= 0.5 (jointly stable) | 372 (was 342) |

Illustrative top-`Delta` edge (post-fix): **ZNF322 -> ZNF557** (`S_algo=1.00`,
`S_cell=0.90`, `S_rep=0.036`, `Delta=0.86`) -- selected in nearly every
cell-subsampling run but in only 1 of 28 donor-aware runs. **NFATC2 ->
IRAK2** (`Delta=0.76`) is a similar case involving an immune-relevant
kinase. This is the textbook pseudoreplication signature the pilot was
designed to surface: apparently strong cell-subsampling stability that
collapses once donor identity is respected.

Illustrative top-`T_stab` edges (unchanged by the fix): several
`RPS4X -> RPL*` ribosomal-protein pairs (biologically expected co-expression
among highly-expressed housekeeping transcripts) and **HES4 -> ISG15**
(`S_algo=1.00, S_cell=1.00, S_rep=1.00, T_stab=1.00`) -- ISG15 is a
canonical interferon-stimulated gene, so a fully donor-robust regulatory
link recovered in an IFN-beta stimulation dataset is biologically
plausible, though this remains an expression-based association, not a
validated causal claim (see `reports/limitations.md`).

## Main numerical results: held-out biological-recovery evaluation (script 09)

Four selection strategies (naive GRNBoost2 importance, S_cell-ranked,
S_rep-ranked, T_stab-ranked) were compared at matched network size
`k in {500, 1000, 2500, 5000}` against CollecTRI (primary reference,
42,990 interactions) and KnockTF (secondary, "if feasible" reference,
downloaded via a public Harmonizome mirror, 101,886 TF-target pairs from
307 perturbed TFs), each against its own degree-preserving null (200
replicates per strategy x k, on the 155,477-pair baseline candidate
universe). Full numbers: `tables/selection_comparison.csv`,
`tables/enrichment_null_summary.csv`, `figures/evaluation/precision_vs_k.{png,pdf}`.

**Headline finding: null-consistent across the board.** Of the 16
(strategy, k) combinations tested against CollecTRI, the smallest empirical
p-value was 0.060 (naive importance, k=1000; enrichment 2.02x its null
median) -- no combination reached the conventional p<0.05 threshold, and
every observed precision fell inside or very close to its own null 95%
band. The KnockTF supplementary analysis (16 more combinations) shows the
same pattern -- smallest empirical p-value 0.26, most far higher. **This is
reported plainly as a null result, not reframed or filtered to manufacture
a positive finding**, per the protocol's explicit instruction that a
null-consistent result is a legitimate, reportable outcome.

**Does T_stab beat naive importance, and by how much?** Comparing raw
(pre-null) precision only (this pilot did not run a formal head-to-head
test between strategies, only each strategy against its own null):

| k | naive precision | T_stab precision | ratio (T_stab / naive) |
|---|---|---|---|
| 500 | 0.0115 | 0.0252 | 2.19x |
| 1000 | 0.0183 | 0.0172 | 0.94x |
| 2500 | 0.0134 | 0.0156 | 1.17x |
| 5000 | 0.0084 | 0.0098 | 1.17x |

T_stab's raw precision is at or above naive importance's at 3 of 4 k
values against CollecTRI (and a similar pattern holds against KnockTF: tied
at k=500, 1.9x at k=1000, 1.66x at k=2500, tied at k=5000) -- a mild,
directionally consistent but small effect. Given that *neither* strategy's
precision is statistically distinguishable from its own degree-preserving
null at this pilot's scale, this comparison should be read as suggestive at
best, not as evidence that joint stability confers a held-out-evaluation
advantage.

## Did the pilot hypothesis receive preliminary support?

**Split result, and both halves matter.**

The *stability* pilot (does donor-aware resampling reveal fragility that
cell-subsampling resampling hides?) received preliminary support: `S_rep >=
0.5` is met by 6x fewer edges than `S_cell >= 0.5` (492 vs. 2,943), and
2,525 edges show `Delta >= 0.3`. This is consistent with the hypothesis
that a nontrivial fraction of GRNBoost2 edges that look stable under naive
cell resampling are substantially more fragile once resampling respects
donor identity. This is preliminary evidence from a single pilot population
(8 donors, one cell type, one condition, pilot-scale run counts) -- see
`reports/limitations.md`.

The *held-out biological-recovery* follow-up (does stability-based
selection recover more independent biological support than naive
importance ranking?) did **not** receive support at this pilot's scale:
every selection strategy, including T_stab, was statistically
indistinguishable from a degree-preserving null against both CollecTRI and
KnockTF. This does not contradict the stability finding above -- a
donor-robust edge can be entirely real and still be a novel or
understudied interaction absent from both references (see
`reports/methodological_research.md`, item 8) -- but it means this pilot
cannot yet claim that donor-aware stability selection improves recovery of
*currently catalogued* regulatory knowledge over naive importance ranking.

Where evidence is inconclusive: the pilot cannot distinguish "biologically
real but donor-heterogeneous regulation" from "GRNBoost2 noise that happens
to be donor-correlated" for any *individual* high-Delta edge, and the
held-out evaluation's 200-null-replicate, single-population, 8-donor design
may simply be underpowered to detect a real but modest recovery advantage
-- both point toward the same next step: scale up donor count, run counts,
and null replicates before drawing a confirmatory conclusion either way
(see `reports/limitations.md`, items 9 and 11).
