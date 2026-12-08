# RNAi validation of the paralog benchmark: results

Plan fixed before the RNAi data were seen: `scripts/benchmark/PLAN_rnai.md` (one observation logged there).
Code: `scripts/benchmark/R00–R04`, `run_rnai_validation.R`. Run on 2026-12-02.
RNAi: DEMETER2 combined (Achilles + DRIVE + Marcotte), figshare 9170975 `gene_effect.csv`,
md5 95a61941dcfb606d382a4fbd8caaf895. Predictors: DepMap Public 26Q3, same definitions as the CRISPR benchmark.

## Data

- 712 RNAi lines, 707 found in the 26Q3 `Model.csv`; **572** with all omics; **63** of them have no 26Q3 CRISPR data.
- 231 of the 259 genes B of the benchmark are in the RNAi matrix.
- Analysed: 3 of 5 CRISPR signal pairs, 110 other paralog pairs, 129 controls, 2 secondary candidates.
  PDS5B→PDS5A is lost because PDS5A is not in the RNAi matrix; STAG2→STAG1 because STAG1 has RNAi data in
  275 lines, only 4 of them STAG2-mutant.

## R1, R2: does the mutation-linked dependency replicate?

| Pair | RNAi n status 1 / 2 | CRISPR β(binary) | RNAi β(binary) | one-sided p, Holm | CRISPR–RNAi r of effect of B |
|---|---|---|---|---|---|
| ARID1A → ARID1B | 44 / 34 | −0.25 | −0.26 | 2.4e−7 | 0.61 |
| EP300 → CREBBP | 27 / 10 | −0.31 | −0.08 | 0.007 | 0.42 |
| SMARCA4 → SMARCA2 | 12 / 36 | −0.19 | −0.24 | 0.007 | 0.73 |

- 3 of 3 analysed signal pairs replicate.
- Controls: 10 of 129 with one-sided p < 0.05 (7.8%; binomial P(≥ 10 | 5%) = 0.11). Other paralog pairs: 5 of 110 (4.5%).
- Pre-specified reading ("≥ 3 of 5 replicate and controls ≤ 10%"): **met**.
- In RNAi alone (two-sided BH among all analysed paralog pairs) only ARID1A→ARID1B reaches q < 0.05; no new pair appears.
- CREBBP→EP300 (q = 0.07 in CRISPR): RNAi β(binary) −0.10, one-sided p = 0.044, but no status-2 > status-1 ordering.

## R3: category 0/1/2

| Pair | CRISPR β(s1) / β(s2) | RNAi β(s1) / β(s2) | one-sided p, β(s2) < β(s1) | RNAi R² among mutants: binary → category → + expr B |
|---|---|---|---|---|
| ARID1A → ARID1B | −0.12 / −0.39 | −0.05 / −0.56 | 2e−11 | −0.05 → 0.33 → 0.38 |
| EP300 → CREBBP | −0.05 / −1.09 | −0.01 / −0.26 | 3e−6 | 0.00 → 0.35 → 0.34 |
| SMARCA4 → SMARCA2 | +0.04 / −0.33 | −0.06 / −0.32 | 0.02 | 0.04 → 0.06 → 0.09 |

- β(status 2) < β(status 1) in 3 of 3 analysed pairs, each with one-sided p < 0.05. The pre-specified "≥ 4 of 5"
  cannot be reached with 3 analysable pairs, so it is not claimed (PLAN_rnai.md, deviation 1).
- In RNAi, status-1 lines are close to status-0 lines in all three pairs; the dependency sits in status 2.

## Prediction ladder (RNAi, mutant lines, patient-grouped nested CV)

| Pair | Category over binary | as fraction of SD | Expression of B |
|---|---|---|---|
| ARID1A → ARID1B | 0.083 [0.031, 0.124] | 0.21 | 0.011 [0.004, 0.020] |
| EP300 → CREBBP | 0.035 [0.010, 0.055] | 0.19 | −0.001 [−0.002, 0.000] |
| SMARCA4 → SMARCA2 | 0.006 [−0.010, 0.019] | 0.01 | 0.009 [0.005, 0.017] |

Median over the 3 pairs: category 0.035 (cluster-bootstrap range 0.006–0.083), expression of B 0.009.
Other paralog pairs and controls: all medians between −0.001 and +0.0001.
The pair-by-pair pattern matches CRISPR: expression of B helps ARID1A→ARID1B and SMARCA4→SMARCA2 and not
EP300→CREBBP in both technologies.

## R5: lines without CRISPR data

Only 7, 4 and 9 mutant lines. β(binary) is negative in all three pairs (−0.19, −0.03, −0.29), none significant.
Too small to count as a replication on its own.

## Secondary candidates

- ARAF → RAF1: 4 partial / 10 complete-loss lines; β(binary) −0.03, one-sided p = 0.17. Not supported.
- RBM10 → RBM5: 3 / 2 lines; not testable in practice.

## Conclusions

1. The mutation-linked dependency of the three analysable signal pairs is seen with a different perturbation
   technology, at a similar size, while controls stay near the nominal false-positive rate.
2. The main methodological finding replicates: status 2 carries the dependency and the category beats the binary
   call; in ARID1A→ARID1B and EP300→CREBBP it raises R² among mutants from about 0 to about 0.35.
3. Expression of B adds a small gain in the same two pairs as in CRISPR.
4. The two new candidates (ARAF→RAF1, RBM10→RBM5) get no support.

## Limitations

- Same predictors (26Q3 mutation calls, expression, lineage) and mostly the same cell lines; only 63 lines are
  new. This tests the measurement of dependency, not the mutation annotation.
- Several of these pairs were originally reported from RNAi screens, so replication of the binary association is
  partly expected. The category and expression results were not tested in those reports.
- 2 of 5 signal pairs cannot be tested; results rest on 3 pairs.
- RNAi and CRISPR effect scales differ; gains are compared within technology.
