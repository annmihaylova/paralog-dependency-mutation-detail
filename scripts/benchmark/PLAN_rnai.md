# RNAi validation of the paralog benchmark: analysis plan

Fixed on 2026-12-02, before the RNAi data were downloaded or looked at.
Changes after that go to "Deviations" at the end, with the date and the reason.

## What was already known when the plan was written

- Mutation benchmark (`PLAN.md`, `results/paralog_benchmark/`): 5 signal pairs among 130 testable paralog pairs
  (ARID1A→ARID1B, STAG2→STAG1, EP300→CREBBP, PDS5B→PDS5A, SMARCA4→SMARCA2), 0 of 157 controls.
  Category 0/1/2 beat the binary call (median gain 0.065), expression of B added a small gain (0.013).
- Deletion benchmark (`PLAN_deletions.md`): ARAF→RAF1 as the only new deletion-driven candidate of sizeable effect.
- Min5 run: RBM10→RBM5 as a candidate.
- All of this was found and measured in one matrix, DepMap 26Q3 `CRISPRGeneEffect`, which already integrates
  Broad Achilles and Sanger Project Score CRISPR screens.

## Question

Do the CRISPR findings hold when the dependency on gene B is measured by a different perturbation
technology (shRNA knockdown), partly in different cell lines?

1. Do the 5 signal pairs show a mutation-linked dependency in RNAi too, while random controls do not?
2. Is the DepMap category (status 2 vs status 1) again more informative than the binary call?
3. Does expression of B again add predictive information?

## What this check can and cannot show

- The outcome changes (RNAi instead of CRISPR); the predictors do not. Mutation status, expression, copy number
  and lineage still come from DepMap 26Q3 for the same cell lines, so errors in the mutation calls are shared.
- Most RNAi lines were also screened by CRISPR. Lines without 26Q3 CRISPR data are analysed separately as the
  most independent subset.
- Several of these pairs were originally reported from RNAi experiments, partly from the same large shRNA
  screens (Achilles, DRIVE). Replicating the binary association in RNAi is therefore
  partly expected and is not independent evidence that the pairs exist. The new part is the category and
  expression results, which those papers did not test.
- RNAi knockdown is incomplete and gene-specific (hairpin quality, coverage in each screen). A pair that does not
  replicate may reflect a poor RNAi measurement of B, not a false CRISPR finding. Correlation between CRISPR and
  RNAi effects of B in shared lines is reported to help judge this.

## Data

- RNAi: DEMETER2 combined dataset (Achilles + Novartis DRIVE + Marcotte breast), DepMap-formatted version
  (figshare 10.6084/m9.figshare.9170975, file `gene_effect.csv`, md5 95a61941dcfb606d382a4fbd8caaf895), saved as
  `data/raw/RNAi_D2_gene_effect.csv`. Rows are ACH- IDs, columns `SYMBOL (Entrez)`; matched to genes by Entrez ID.
  Used as published, no rescaling.
- Everything else: DepMap Public 26Q3, the same files and the same feature definitions as `PLAN.md`.
  ACH- IDs that are missing from the 26Q3 `Model.csv` are dropped and counted.

## Cohort for each ordered pair

Lines with an RNAi effect of B, damaging status of A, expression of A, copy number of A, expression of B and
OncotreeLineage; the step-01 exclusion rules; `lineage_group` (< 15 lines → Other) recomputed within the RNAi cohort.
Unlike `PLAN.md`, CRISPR data are not required. The 26Q3 default entry of each model is used for all omics.

## Pairs

- Main set: the same 130 paralog pairs and 157 controls as the mutation benchmark (`B01_pairs.csv`), so the
  signal/non-signal labels come from CRISPR and are fixed before RNAi is seen.
- A pair is analysed if B is in the RNAi matrix and its RNAi cohort has ≥ 5 lines with status > 0.
- Secondary: RBM10→RBM5 (min5 candidate) and ARAF→RAF1 (deletion candidate; categories intact / partial /
  complete, with confident HD calls from `PLAN_deletions.md` counted as complete loss).

## Primary analyses (the 5 signal pairs)

Association as in `PLAN.md`: `effect ~ binary + expression_A + lineage_group` and
`effect ~ factor(status) + expression_A + lineage_group`, cluster-robust SE by PatientID (HC1).

- R1, replication: for each signal pair, one-sided test of β(binary) < 0; replicated if Holm-adjusted p < 0.05
  over the 5 pairs.
- R2, specificity: the same one-sided test in every control; the fraction with p < 0.05 (expected about 5%) is
  compared with the signal pairs. Non-signal paralog pairs are reported the same way.
- R3, category: for each signal pair, one-sided test of β(status 2) − β(status 1) < 0 (same cluster-robust
  covariance); and the prediction ladder below.
- R4, paralog expression: G_paralog_expr from the ladder.

Pre-specified reading:
- "The mutation-linked dependency replicates in RNAi" if ≥ 3 of 5 signal pairs replicate under R1 and at most
  10% of controls reach p < 0.05.
- "Category ordering replicates" if β(status 2) < β(status 1) in ≥ 4 of 5 signal pairs.
- Gains are reported with intervals; with 5 pairs no cross-pair hypothesis test is treated as confirmatory.

## Prediction ladder

Same code and settings as `PLAN.md` (ridge, patient-grouped nested CV, 3 × 5 outer, 5 inner), models
K, A, B, E (C, D and F are dropped: they did not carry signal in CRISPR and the RNAi cohorts are smaller).
Run for every analysed pair whose RNAi cohort has ≥ 5 status-1 and ≥ 5 status-2 lines.
Gains on mutant lines in RNAi effect units and as a fraction of the SD of the RNAi effect among mutants
(the RNAi and CRISPR scales differ). Per-pair patient bootstrap (500); across signal pairs, median with a
cluster bootstrap over gene A (2000), descriptive.

## Descriptive and exploratory

- CRISPR–RNAi Pearson correlation of the effect of B across shared lines, per pair.
- R5, most independent subset: lines in the RNAi cohort without 26Q3 CRISPR data; β(binary) per signal pair
  if ≥ 3 such mutant lines (sign and estimate only).
- Exploratory discovery in RNAi alone: two-sided BH q < 0.05 for β(binary) among all analysed paralog pairs;
  any pair found only here is a candidate, not a finding.

Seed 20261203.

## Deviations

1. **2026-12-02, observation after building the inputs, not a change.** Only 3 of the 5 signal pairs can be
   analysed: PDS5A is not in the RNAi matrix, and STAG1 has RNAi data in 275 lines, of which only 4 are
   STAG2-mutant (below the ≥ 5 rule). The "≥ 4 of 5" reading for the category ordering therefore cannot be
   reached by construction; the result is reported as "k of 3 analysed pairs", and the reading is not claimed.
   Thresholds were not changed.
