# Limitations

This pilot is a first-stage stress test, not a validated, publication-ready
result. The following limitations should be read alongside
`reports/initial_analysis.md` and `reports/run_summary.md`.

## 1. Only eight donors

The Kang et al. 2018 dataset provides exactly 8 donors. All donor-aware
statistics (`S_rep`, leave-one-donor-out folds, donor-subset resampling) are
computed over this small population. Eight donors is enough to detect large,
donor-driven instabilities but is not enough to estimate `S_rep` with tight
confidence, and generalization claims beyond this specific cohort (age,
sex, disease status, genetic background of these 8 lupus patients) are not
supported by this pilot.

## 2. Dependence among overlapping donor folds

Leave-one-donor-out folds share 6 of 8 donors pairwise; the 20 repeated
donor-subset runs (6-of-8 donors each) overlap even more heavily. These
folds are **not independent observations** and `S_rep` must be reported and
read descriptively (a selection frequency across correlated resamples), not
treated as if it came from independent replicate donors or used to compute
a naive binomial confidence interval.

## 3. Expression-based, not causal, GRN inference

GRNBoost2 infers predictive (feature-importance-based) relationships between
TF and target expression. It does not establish causality, direction of
regulation (activation vs. repression), or mechanism. No claim in this
project's outputs should be read as "TF X causally regulates gene Y" --
only "TF X's expression was found predictive of gene Y's expression, with
the observed stability profile."

## 4. GRNBoost2 stochasticity

GRNBoost2's underlying gradient-boosted regressors are stochastic (random
feature/subsample selection per boosting iteration). `S_algo` quantifies
this directly; even at fixed data and features, no edge reaches `S_algo=1.0`
with certainty from a small number of seeds (this pilot uses 5). Treat
`S_algo` as itself a rough estimate.

## 5. Feature-selection dependence

The GRN is restricted to a fixed feature universe (HVGs union measured
TFs, selected once on the balanced population; see
`tables/feature_selection_summary.csv`). A different HVG count, a different
TF reference list, or selecting HVGs before vs. after balancing would change
which genes are even eligible to appear as edges. Stability scores are
conditional on this fixed feature set, not on gene selection itself.

## 6. Cell-state restriction

The primary population is restricted to one cell type (CD14+ monocytes) and
one condition (IFN-beta stimulated). Findings here do not necessarily
generalize to other PBMC cell types, to the unstimulated condition, or to
other stimuli. Control and stimulated cells were deliberately never pooled
in the primary GRN (state confounding; see
`reports/methodological_research.md`, item 9).

## 7. Unequal cell recovery across donors

Donors contribute unequal numbers of CD14+ monocytes even after QC (range
recorded in `tables/primary_population_counts.csv`). Donor-level balancing
(equal `n_per_donor` cells sampled from every retained donor) mitigates but
does not eliminate downstream effects of this imbalance -- donors with many
more available cells before balancing may still differ systematically
(e.g., in overall health/inflammation status) from donors with few.

## 8. Database coverage bias

CollecTRI (and its predecessor DoRothEA) are literature-curated and
therefore biased toward well-studied transcription factors and toward
bulk/generic regulatory contexts rather than this specific cell-type/
condition combination (see `reports/methodological_research.md`, item 8).
The exploratory CollecTRI annotation in this pilot should not be read as an
independent validation of inferred edges.

## 9. Pilot-sized resampling

Run counts (5 algorithmic seeds, 10 cell-subsample runs, 20 donor-subset
runs plus up to 8 leave-one-donor-out folds) were chosen to be
"computationally manageable" per the protocol, not to achieve any particular
statistical power. Selection-frequency estimates from this few runs have
substantial Monte Carlo noise, especially near `S=0.5`. A follow-up at
larger scale (more seeds/subsamples/donor-subsets) is recommended before any
confirmatory claim (see `reports/run_summary.md`, "next recommended
experiment").

## 10. Why absence from a regulatory reference is not evidence of a false edge

Repeated for emphasis because it is easy to misread the outputs this way:
`*_status == "not_found_in_reference"` means exactly that -- the edge was
not found in this specific curated/perturbational resource at this time --
and must not be interpreted as "this edge is false" or "this edge was
refuted." Reference databases have well-documented, literature-driven
coverage gaps (`reports/methodological_research.md`, item 8); a
`T_stab`-stable edge absent from CollecTRI or KnockTF is a candidate for
novel, understudied, or cell-state-specific regulation, not a discredited
one. `*_status == "contradicted"` is weaker still than "false": it means
only the reverse pair has directional support, never that the forward edge
was specifically tested and refuted (see `reports/methodological_research.md`, item 8).

## 11. Held-out evaluation (script 09) has its own pilot-scale caveats

- **Reduced null replicate count.** The degree-preserving null used 200
  replicates per (strategy, k) combination rather than the protocol's
  mentioned default of 1000, based on an empirical timing benchmark on this
  project's real candidate universe (documented in `config/pilot.yaml` and
  `reports/run_summary.md`). This bounds the empirical p-value's resolution
  to roughly 1/201 and widens the reported null 95% band relative to a
  larger-replicate run.
- **Null under-mixing at small k.** The double-edge-swap null did not
  always reach its full target swap count, especially at `k=500` (the
  candidate universe's local density around a small edge set limits how
  many valid swaps exist); the achieved swap fraction is recorded per
  (strategy, k) in `tables/enrichment_null_summary.csv`
  (`mean_swap_success_fraction`) rather than silently assumed to be 1.0.
  Under-mixed nulls are *conservative* in one specific sense (they retain
  more of the observed network's original structure than a fully mixed
  null would), so an enrichment finding at small k should be read as a
  lower bound on how distinguishable the strategy is from chance, not an
  exact estimate.
- **KnockTF is functional, not purely mechanistic, evidence.** A supported
  KnockTF edge means "target changed significantly on TF knockdown," which
  can reflect indirect/downstream cascade effects rather than direct
  regulation -- this is the intended orthogonality with CollecTRI (see
  `reports/methodological_research.md`, item 7), but it also means KnockTF
  precision is not directly comparable in kind to CollecTRI precision, and
  the two should be read side by side rather than pooled into one score.
- **Matched-k comparison, not matched-content comparison.** Strategies are
  compared at the same *count* of selected edges, not the same edges --
  differences in precision at a given k can reflect genuinely different
  edge sets as well as ranking quality, and the interpretation guardrails
  in `reports/run_summary.md` state plainly whether any strategy actually
  separated from the null band rather than assuming it must.
