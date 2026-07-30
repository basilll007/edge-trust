# Methodological Notes (companion to `sources.bib` / `source_manifest.csv`)

This file records short, implementation-facing notes per source that did not
fit into the narrative review (`reports/methodological_research.md`).

- **kang2018multiplexed**: Confirmed empirically (not just from the paper)
  that the `pertpy.data.kang_2018()` object exposes donor identity under the
  column `replicate` and condition under `label`, both category dtype, with
  8 unique donor values and 2 condition values. See `tables/obs_columns.csv`.
- **moerman2019grnboost2**: The official `aertslab/arboreto` GitHub
  repository's `master` branch is identical to PyPI `arboreto==0.1.6`
  (last released 2018) -- there has been no compatibility release for
  modern Dask/Distributed. See `logs/environment_repair.log` for the
  resulting compatibility workaround (explicit `Client` construction).
- **lambert2018human / aertslab_tflist**: The TF list actually downloaded
  during this run is recorded verbatim at `data/external/
  human_transcription_factors.txt`; its size and intersection with the
  measured gene set are in `tables/feature_selection_summary.csv`.
- **muller-dott2023collectri**: exploratory-only status is enforced in code
  in `src/trustworthy_grn/evaluation.py::annotate_with_collectri` -- the
  function signature only ever returns a categorical status column, never a
  numeric score that could be silently averaged into `T_stab`.
- **meinshausen2010stability / liu2010stars**: neither paper's exact
  theoretical guarantees (e.g. error-control bounds under stability
  selection) are claimed here; only the general "selection frequency across
  resamples as evidence" principle is adopted, at pilot scale (small numbers
  of resamples), so no formal error-control claims should be attached to
  `S_algo`/`S_cell`/`S_rep` at this stage.

All DOIs above should be independently re-verified against the publisher
record before this project's findings are submitted or shared externally;
they were recorded from the authors' domain knowledge of the primary
literature at review time rather than fetched from a live bibliographic
database during this pipeline run.
