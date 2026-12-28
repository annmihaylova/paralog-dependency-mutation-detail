# Paralog benchmark: results (DepMap Public 26Q3)

Plan fixed before the run: `scripts/benchmark/PLAN.md` (deviations listed there).
Code: `scripts/benchmark/B00–B04`, `run_benchmark.R`; test: `tests/test_benchmark_synthetic.R`.
Run on 2026-12-01; R 4.3.3, glmnet 4.1.8.

## Universe

- Ensembl 111 paralog pairs with min. sequence identity ≥ 0.20, both directions (Dennler & Ryan 2025 data).
- Gene A needs ≥ 10 lines with status 1 and ≥ 10 with status 2: **33 genes A**, 136 ordered paralog pairs
  (130 analysed; 6 lost after joining gene B), 165 matched random controls (157 analysed).
- Cohorts are the same as in the four-pair pipeline: ARID1A→ARID1B gives n = 1214, 71 status-1 and
  68 status-2 lines, β(status 1) = −0.124, β(status 2) = −0.391, identical to step 02.

## Association: which pairs show a mutation-linked dependency

Signal pair = β(binary) < 0 with BH q < 0.05 (cluster-robust SE by patient).

| Pair | n status 1 / 2 | β status 1 | β status 2 | q (binary) | Screen SL label |
|---|---|---|---|---|---|
| ARID1A → ARID1B | 71 / 68 | −0.12 | −0.39 | 7.5e−10 | SL |
| STAG2 → STAG1 | 14 / 15 | −0.26 | −0.86 | 2.3e−5 | SL |
| EP300 → CREBBP | 55 / 18 | −0.05 | −1.09 | 2.3e−4 | SL |
| PDS5B → PDS5A | 26 / 15 | −0.17 | −0.98 | 2.3e−4 | SL |
| SMARCA4 → SMARCA2 | 20 / 42 | +0.04 | −0.33 | 0.035 | SL |
| CREBBP → EP300 (not signal) | 51 / 14 | −0.11 | −0.51 | 0.070 | SL |

- 5 of 130 paralog pairs are signal pairs; all 5 carry the SL label from combinatorial screens.
- 4 paralog pairs have significant **positive** β (weaker dependency in mutants): RB1→RBL1, RB1→RBL2,
  CDH11→CDH18, DOCK3→DOCK2.
- Controls: 0 of 157 with q < 0.05.
- Note added 2026-12-25 (post hoc, `results/paralog_checks/CHECKS_RESULTS.md`): no control passes BH, but 9.6% of
  controls reach nominal p < 0.05 for the binary call and for status 2, so the cluster-robust p-values are about
  twice too small. With the status-2 coefficient as the signal rule, CREBBP → EP300 (q = 0.013) would also be a
  signal pair.

## Prediction ladder (mutant lines, patient-grouped nested CV)

Gain = RMSE reduction on mutant lines (gene-effect units), 95% patient-bootstrap interval.

| Pair | SD of effect in mutants | Category over binary (A→B) | CN of A (B→C) | VAF + LoF counts (C→D) | Expression of B (B→E) | Mutant × expr B (E→F) | R² best model |
|---|---|---|---|---|---|---|---|
| ARID1A → ARID1B | 0.37 | 0.022 [0.004, 0.042] | 0.000 | 0.000 [−0.005, 0.005] | 0.013 [0.003, 0.024] | 0.007 [−0.001, 0.014] | 0.18 |
| STAG2 → STAG1 | 0.61 | 0.065 [−0.018, 0.130] | 0.000 | 0.017 [−0.015, 0.045] | 0.026 [0.009, 0.041] | 0.017 [−0.005, 0.040] | 0.34 |
| EP300 → CREBBP | 0.59 | 0.189 [0.099, 0.264] | −0.002 | −0.016 [−0.045, 0.006] | 0.010 [−0.007, 0.026] | −0.005 [−0.008, −0.001] | 0.54 |
| PDS5B → PDS5A | 0.63 | 0.123 [0.040, 0.197] | 0.001 | 0.022 [0.002, 0.053] | 0.003 [−0.003, 0.012] | 0.002 [−0.003, 0.008] | 0.40 |
| SMARCA4 → SMARCA2 | 0.53 | 0.025 [−0.005, 0.050] | 0.001 | −0.013 [−0.028, −0.002] | 0.013 [0.010, 0.017] | 0.042 [0.006, 0.076] | 0.40 |

Across the 5 signal pairs (median, 95% cluster bootstrap over genes A):

| Gain | Median | 95% CI | Pre-specified hypothesis |
|---|---|---|---|
| Binary over no mutation | 0.058 | [0.017, 0.156] | — |
| Category over binary | 0.065 | [0.022, 0.189] | H1 supported |
| CN of A | 0.000 | [−0.002, 0.001] | — |
| VAF + LoF counts | 0.000 | [−0.016, 0.022] | H2 (practically zero) **not shown**: interval too wide |
| Expression of B | 0.013 | [0.003, 0.026] | H3 supported |
| Mutant × expression B | 0.007 | [−0.005, 0.042] | — |
| Category, paralog minus control | 0.066 | [0.023, 0.190] | H4a supported |
| Expression B, paralog minus control | 0.013 | [0.003, 0.026] | H4b supported |

In the 125 non-signal paralog pairs and in all controls every gain is ≈ 0 (median −0.001 to +0.0001):
without a dependency to predict, extra annotation only adds a small overfitting penalty.

## Exploratory sensitivity (≥ 5 / ≥ 5 lines; deviation 3)

87 genes A, 414 paralog pairs, 421 controls. Still 5 signal pairs: the same except SMARCA4→SMARCA2
(drops out under the larger BH family) and **RBM10→RBM5** (14 / 6 lines, β binary −0.39, q = 0.034),
which is a candidate only. Controls: 1 of 421 with q < 0.05. Category and VAF intervals widen;
expression of B stays positive (median 0.008 [0.0001, 0.019]).

## Conclusions

1. A mutation-linked paralog dependency is rare in DepMap: 5 of 130 testable pairs (5 of 414 with relaxed
   thresholds), all of them pairs already known as synthetic lethal. The test is specific: 0 of 157 controls.
2. Where the dependency exists, the four-pair pattern holds: the DepMap category beats the binary call, paralog
   expression adds a further small gain, and copy number of gene A adds nothing.
3. Variant detail (VAF, LoF counts) is not consistently useful: it helps PDS5B→PDS5A and possibly STAG2→STAG1,
   and makes SMARCA4→SMARCA2 worse. With 5 pairs this cannot be called "no effect"; it is "no consistent effect".
4. The best models explain 18–54% of the variance among mutant lines.

## Limitations

Few genes A pass the mutant-count rule, so the cross-pair statistics rest on 5 clusters. Signal pairs are
selected and evaluated on the same data. Status 2 is DepMap's category, not proven biallelic loss.
No independent dataset.
