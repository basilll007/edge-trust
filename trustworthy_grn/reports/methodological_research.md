# Methodological Research

This review was conducted before finalizing the implementation choices in
`src/trustworthy_grn/` and `config/pilot.yaml`. Full citation records are in
`references/sources.bib` and `references/source_manifest.csv`. No item below
changed the scientific objective stated in the task; where a source
sharpened or constrained an implementation choice, that is noted explicitly.

## 1. Kang et al. dataset structure and donor labels

Kang et al. (2018) [`kang2018multiplexed`] multiplexed PBMCs from 8 lupus
patients into pooled 10x Genomics runs, split each pool into an
IFN-beta-stimulated and an unstimulated (control) aliquot, and used natural
genetic variation (SNPs) to computationally demultiplex droplets back to
their donor of origin post-hoc. This has two direct implementation
consequences:

- The "donor" field is a *post-hoc demultiplexing assignment*, not a
  physically separated batch -- donors were pooled and processed together in
  the same 10x run per condition. This actually *strengthens* the
  donor-vs-cell distinction this project tests: technical (batch) effects
  are largely shared across donors within a run, so any edge instability
  across donors is more likely to reflect genuine donor-level biological
  variation than confounded technical batch variation.
- In the specific processed object retrieved via `pertpy.data.kang_2018()`,
  the donor column is named `replicate` (values like `patient_1015`) and the
  condition column is named `label` (`ctrl`/`stim`) rather than the `ind`/
  `stim` names used in some other distributions of this dataset. This is
  exactly the kind of column-naming drift the task warned about, and is why
  `trustworthy_grn.metadata.audit_obs()` uses semantic name-hint scoring
  plus cardinality checks rather than hard-coded column names. Confirmed by
  running the actual audit (see `reports/data_audit.md`): 8 donors, 2
  conditions, 8 cell types, no separate batch column was identifiable
  (donor and 10x run are confounded in this processed object, consistent
  with the design above).

## 2. GRNBoost2 assumptions, input format, stochasticity, and output interpretation

Moerman et al. (2019) [`moerman2019grnboost2`] describe GRNBoost2 as a
GRN-inference method that, per target gene, regresses that gene's expression
on the expression of candidate transcription factors using stochastic
gradient boosting (scikit-learn `GradientBoostingRegressor`), then ranks
TF-target pairs by feature importance aggregated across all target-gene
models. Consequences enforced in `src/trustworthy_grn/grn.py`:

- Input is expected as an observations (cells) x genes matrix, with a
  separate TF name list that must be a subset of the gene columns
  (`run_grnboost2` validates this and raises otherwise).
- Stochasticity enters through the GBM's random feature/subsample selection
  at each boosting iteration; a `seed` argument controls this, which is
  exactly what our algorithmic-stability arm (`S_algo`) varies while holding
  the data fixed.
- Output is an edge list of `(TF, target, importance)` triples. Importance
  is a *split-gain-based* measure of predictive relevance, not a signed or
  causal effect size -- it cannot distinguish activation from repression and
  says nothing about mechanism. This is why the pipeline never derives sign
  or causal claims from importance, and why validated post-processing here
  is limited to self-loop removal, descending sort, and fixed top-k
  truncation (never re-scaling or re-interpreting the magnitude).
- GRNBoost2 has no intrinsic notion of "significance" or an edge p-value;
  its ranked list is a point estimate. Aggregating across resampled fits
  (as done here) is necessary to obtain any measure of confidence at all.

## 3. Pseudoreplication in single-cell studies

Pseudoreplication (Hurlbert, 1984 [`hurlbert1984pseudoreplication`]) occurs
when statistically non-independent observational units (e.g., cells from
the same donor, which share genotype, environment, and technical
processing) are treated as independent replicates, artificially inflating
apparent statistical confidence. Squair et al. (2021)
[`squair2021confronting`] demonstrate this concretely for single-cell
differential expression: cell-level tests that ignore donor structure
produce false-discovery rates far above their nominal level, and the
correct unit of replication is the donor (or pseudobulk sample), not the
cell. Crowell et al. (2020) [`crowell2020muscat`] operationalize the fix via
donor-level pseudobulk aggregation.

This is the single most important methodological constraint on this
project's design: it is why the protocol explicitly forbids describing
cells from one donor as independent biological replicates, and why
"cell-subsampling stability" (`S_cell`, which resamples cells while donors
stay mixed) is kept conceptually and computationally separate from
"donor-aware stability" (`S_rep`, which resamples/withholds whole donors).
An edge with high `S_cell` but low `S_rep` is a textbook pseudoreplication
signature: it looks robust when the true unit of replication (cells) is
oversampled per donor, but is actually driven by a small number of donors.

## 4. Stability selection and StARS

Meinshausen & Buhlmann (2010) [`meinshausen2010stability`] formalize
stability selection: fit a model repeatedly on resampled/subsampled data and
use each feature's *selection frequency* across fits, rather than a single
fit's point estimate, as the evidence measure -- features selected in a
large, stable fraction of resamples are far less likely to be resampling
artifacts. Liu, Roeder & Wasserman (2010) [`liu2010stars`] apply the same
idea (StARS) specifically to graphical-model edge selection, choosing
regularization by the variability of the *edge set* across subsamples.

This project's `S_algo`, `S_cell`, `S_rep` are all selection-frequency
scores in this tradition, generalized to three distinct resampling schemes
(seed, cells, donors) instead of one. `T_stab = min(S_cell, S_rep)` follows
the StARS logic of requiring stability under the *most demanding* applicable
resampling scheme, not any one of them in isolation.

## 5. Donor-aware or replicate-aware validation of single-cell GRNs

There is, to our knowledge, no widely standardized "donor-aware GRN
stability" protocol in the literature at the resolution this project
implements (per-edge selection frequency under leave-one-donor-out and
repeated donor-subset resampling). This project's core methodological
contribution is combining the stability-selection framework (item 4) with
the pseudoreplication-aware replication unit (item 3) specifically for
GRNBoost2 edges. Benchmark papers such as Pratapa et al. (2020, BEELINE)
[`pratapa2020benchmarking`] evaluate GRN-inference accuracy against ground
truth or synthetic data but do not, to our knowledge, evaluate cross-donor
generalization in the way implemented here. This gap is exactly what
motivates treating this as a pilot/stress-test rather than a validated,
published protocol.

## 6. Suitable human transcription-factor lists

Lambert et al. (2018) [`lambert2018human`] curate a comprehensive,
literature-reviewed catalogue of ~1600-1900 human transcription factors
(depending on confidence tier), now the de facto standard TF universe for
SCENIC/GRNBoost2-style pipelines. This project downloads the actively
maintained `allTFs_hg38.txt` mirror of that list from Aertslab's cisTarget
resources [`aertslab_tflist`] at pipeline run time (`data/external/
human_transcription_factors.txt`, with provenance recorded in
`tables/feature_selection_summary.csv`), rather than deriving a TF universe
from CollecTRI or any other evaluation resource -- keeping the regulator
universe used for *inference* independent of the resource used for later
*exploratory annotation* (see item 7-8).

## 7. CollecTRI and mechanism-based regulatory evidence

Muller-Dott et al. (2023) [`muller-dott2023collectri`] introduce CollecTRI,
a literature-curated, mechanism-annotated collection of TF-target
interactions (an expansion of the earlier DoRothEA resource) accessed here
via `decoupler`/`omnipath` [`badia-i-mompel2022decoupler`,
`turei2021omnipath`]. Per the protocol, CollecTRI is used *only* as a
clearly labeled held-out annotation (`supported` / `contradicted` /
`not_found_in_reference` / `unevaluable`; see item 8), never mixed into
`T_stab`, and never used to infer activation/repression sign from
GRNBoost2's unsigned importance -- CollecTRI's own sign/mechanism
annotations are a separate piece of information from GRNBoost2's
importance, and the two must not be conflated.

A second, independent reference -- KnockTF (Feng et al. 2020
[`feng2020knocktf`]), a curated database of TF knockdown/knockout
differential-expression profiles, accessed via a public Harmonizome bulk
mirror -- is used in `scripts/09_held_out_evaluation.py` as a supplementary
check, "if feasible" per the protocol. KnockTF is genuinely orthogonal
evidence to CollecTRI in kind, not just in coverage: CollecTRI captures
literature-curated, largely *direct* regulatory claims, while KnockTF
captures *functional* perturbation effects that may be direct or indirect
(a knockdown can shift a gene's expression through a downstream cascade
without the knocked-down TF binding its promoter). Agreement between the
two is therefore stronger evidence than either alone; disagreement does not
imply either is wrong, since they are measuring related but distinct
things.

## 8. Why absence from a reference database is not proof that an edge is false

Garcia-Alonso et al. (2019) [`garcia-alonso2019benchmark`], introducing the
DoRothEA confidence-tiering system CollecTRI builds on, explicitly document
that TF-target regulatory databases have highly uneven, literature-biased
coverage: well-studied TFs (e.g., classic immune transcription factors) are
disproportionately represented relative to less-studied ones, and
cell-type/condition-specific regulation is systematically under-curated
relative to bulk/generic annotations. An edge absent from CollecTRI may
therefore reflect (a) a genuinely spurious inference, (b) a real but
understudied regulatory relationship, or (c) a relationship real only in
the specific cell state studied here (IFN-beta-stimulated CD14 monocytes)
that the literature has not yet captured. This is why
`trustworthy_grn.evaluation.tag_edge_support()` uses the four-way label
`supported` / `contradicted` / `not_found_in_reference` / `unevaluable`,
and the codebase and reports never describe a `not_found_in_reference` edge
as "false" or "refuted." Note that `contradicted` is deliberately a
*narrower and weaker* claim than "false" too: it fires only when the
reference has directional evidence for the reverse pair (target -> TF) and
no evidence for the forward pair -- it does not mean the forward edge was
specifically tested and refuted, since most curated databases do not record
negative results (interactions explicitly tested and found absent) at all.

## 9. State confounding in GRN inference

Pratapa et al. (2020) [`pratapa2020benchmarking`] (the BEELINE benchmark)
document that single-cell GRN-inference methods, including tree-ensemble
methods like GENIE3/GRNBoost2, are vulnerable to confounding by shared
cell-state structure (e.g., cell-cycle phase, differentiation trajectory, or
here, IFN-stimulation-induced transcriptional state): two genes driven by
the same latent state axis can appear strongly "regulatorily" linked to a
common TF without a direct regulatory relationship. This project does not
attempt to deconfound state from regulation (out of scope for the pilot),
but it does enforce two guardrails motivated by this literature: (a)
control and stimulated cells are never pooled in the primary GRN (state is
not marginalized away), and (b) UMAP visualizations are explicitly labeled
"visualization only" and are never used as evidence for or against a
regulatory edge, since UMAP proximity reflects the same confounded
state structure.

## 10. Appropriate null models for TF-target edge enrichment

A properly specified null model for testing whether an observed
CollecTRI-supported fraction (or any downstream enrichment statistic)
exceeds chance must permute or resample in a way that preserves the
in-degree/out-degree structure of the inferred network and the size of the
reference database (e.g., degree-preserving edge permutation, or resampling
random TF-target pairs matched on the same marginal TF and target
frequencies as the observed top-k set), rather than a naive uniform-random
pairing that would systematically understate the null enrichment rate for
highly connected hub TFs.

**This design is now implemented** in `scripts/09_held_out_evaluation.py` /
`trustworthy_grn.evaluation.degree_preserving_null()`: a configuration-model-
style double-edge-swap randomization that exactly preserves every TF's
out-degree and every target's in-degree, restricted to the baseline
GRNBoost2 candidate universe (155,477 scored pairs) so the null never
proposes a TF-target combination that was never actually scored. Each
selection strategy's top-`k` network gets its own null distribution (200
replicates per strategy x k, a documented pilot-scale reduction from the
1000-replicate protocol default for compute tractability -- see
`reports/run_summary.md`), and enrichment/empirical-p-value are reported
against that strategy-and-k-specific null, not a single shared null. The
evaluation was run *after* all stability scores were finalized, using a
pre-specified k-grid (the same `evaluation_k` used throughout the pilot)
and pre-specified strategies (naive importance, S_cell, S_rep, T_stab) --
no threshold was chosen by looking at the CollecTRI/KnockTF overlap first,
which is what avoids the circularity flagged in `reports/limitations.md`.

## Note on scope

None of the above literature review altered the scientific objective as
stated (donor-aware vs. cell-subsampling stability of GRNBoost2 edges). It
did concretely shape: (a) the metadata-detection design (item 1), (b) the
explicit-client GRNBoost2 execution pattern and the refusal to derive
causal/sign claims from importance (item 2), (c) the three-scheme stability
design and the primary Delta/T_stab diagnostic (items 3-4), (d) the
TF-universe download source (item 6), and (e) the strict separation of
CollecTRI as exploratory-only evidence (items 7-8, 10).
