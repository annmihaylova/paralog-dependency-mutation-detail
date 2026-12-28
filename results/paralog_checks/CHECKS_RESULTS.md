# Post hoc checks from the result tables

Added on 2026-12-25 after a review of the finished analyses. **Nothing here was pre-specified.** The script
`scripts/benchmark/C01_checks_from_tables.R` reads only tables that are already in `results/` and needs no DepMap
files. It does not change any earlier result; it shows how far three earlier summaries can be trusted.

## C1: the pooled differences hide large differences between pairs

`tables/C01_pooled_heterogeneity.csv`. "Fixed" is the inverse-variance mean used in the pre-specified summaries
(`Z03_pooled_bi_minus_mono.csv`, `P02_pooled.csv`). "Random" allows the true difference to vary between pairs
(DerSimonian–Laird, Hartung–Knapp interval with k − 1 degrees of freedom).

| Analysis | Pairs | Range of per-pair estimates | Fixed, 95% CI | I² | Random, 95% CI |
|---|---|---|---|---|---|
| CRISPR, bi − mono | 5 | −1.14 to −0.35 | −0.53 [−0.63, −0.42] | 85% | −0.69 [−1.16, −0.22] |
| CRISPR, + MSIScore | 5 | −1.14 to −0.35 | −0.53 [−0.64, −0.42] | 85% | −0.69 [−1.15, −0.23] |
| CRISPR, MSI-high lines excluded | 4 | −1.06 to −0.33 | −0.46 [−0.59, −0.32] | 76% | −0.56 [−1.09, −0.04] |
| RNAi, bi − mono | 3 | −0.56 to −0.22 | −0.33 [−0.43, −0.22] | 74% | −0.35 [−0.84, 0.14] |
| CCLE protein, status 2 − status 1 | 5 | −3.09 to −0.35 | −2.05 [−2.50, −1.60] | 82% | −1.94 [−3.62, −0.27] |
| CCLE protein, bi − mono | 4 | −5.07 to −1.09 | −3.45 [−3.88, −3.01] | 93% | −3.14 [−5.91, −0.37] |

- The pairs do not share one common difference (I² 74–93%). The fixed-effect value is pulled towards
  ARID1A → ARID1B, the pair with the most lines and the smallest difference, and its interval is too narrow.
- The sign is the same in every pair, and the CRISPR random-effects interval stays below 0.
- In RNAi the random-effects interval includes 0: three pairs are too few to pool. Each of the three pairs has
  one-sided p < 0.05 on its own (`Z03_signal_pairs_zygosity.csv`).
- ProCan has 2 genes; its random-effects interval is not informative (see the table).
- "MSI-high lines excluded" has 4 pairs, not 5: PDS5B → PDS5A has no estimate there, because 31 of its 41 mutant
  lines are MSI-high (`tables/C01_pairs_without_estimate.csv`). For this pair biallelic loss cannot be separated
  from MSI by exclusion; only the MSIScore covariate model covers it.

## C2: the cluster-robust p-values are too small

`tables/C02_test_calibration.csv`. Random controls are not expected to show an association, so about 5% should
reach nominal p < 0.05.

| Run | Group | Pairs | p(binary) < 0.05 | p(status 1) < 0.05 | p(status 2) < 0.05 |
|---|---|---|---|---|---|
| main (≥ 10 / ≥ 10 lines) | random controls | 157 | 9.6% | 5.1% | 9.6% |
| main | paralog pairs without the 5 signal pairs | 125 | 7.2% | 7.2% | 11.2% |
| relaxed (≥ 5 / ≥ 5 lines) | random controls | 421 | 6.2% | 8.3% | 9.3% |
| relaxed | paralog pairs without the signal pairs | 409 | 11.5% | 11.0% | 11.2% |

- Nominal p-values reject about twice as often as they should. Leaving out TP53 as gene A (its status goes with
  many unrelated dependencies) does not change this (9.9% and 9.1% for status 2).
- The likely reason is the HC1 cluster-robust variance with few mutant lines: with 5 status-2 lines the relaxed run
  gives control p-values down to 3e−5 (CSMD1 → EPHA4) for an effect of +0.10.
- The four strongest signal pairs have q ≤ 3e−4 and do not depend on this. SMARCA4 → SMARCA2 (q = 0.035) and all
  per-pair zygosity p-values from groups of 6–15 lines should be read with this inflation in mind. A permutation
  test or a small-sample correction is the planned fix; it needs the cell-line data.

## C3: what a status-2 signal rule would have selected

`tables/C03_signal_rule_status2.csv`. The pre-specified rule tests the binary call. Because the main result is that
status 2 carries the dependency, this table shows which pairs pass BH q < 0.05 on the status-2 coefficient instead.
It is a description of the same data, not a new selection.

- Main run, negative direction: the same five signal pairs, plus CREBBP → EP300 (β −0.51, q = 0.013) and
  DNAH9 → DNAH14 (β −0.07, q = 0.033; a very small effect in a family of long, often mutated genes).
- Main run, positive direction: RB1 → RBL1, RB1 → RBL2, CDH11 → CDH18, SMAD4 → SMAD6. Controls: none.
- Relaxed run: 16 paralog pairs and 3 controls pass, several of them with 5 status-2 lines and effects below 0.15.
  With groups this small the rule is not specific (see C2).

## Reproducibility note

Step 13 of the four-pair pipeline was re-run on 2026-12-25 from the stored out-of-fold predictions
(`12_extended_oof_predictions.csv`) on Linux, R 4.3.3. All 128 gains, intervals and p-values agree with the stored
table from Windows, R 4.6.1, to 1e−15. The only change to that table is the `comparison` label, which was wrong
(`... -> to`) and is now built from `from` and `to`.
