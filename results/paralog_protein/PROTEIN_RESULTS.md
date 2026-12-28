# Protein of gene A: results

Plan fixed before the proteomics data were downloaded: `scripts/benchmark/PLAN_protein.md` (one logged deviation).
Code: `scripts/benchmark/P00–P03`, `run_protein.R`. Run on 2026-12-02. Lines are the CRISPR cohort of the benchmark
(DepMap 26Q3) with zygosity classes from `PLAN_zygosity.md`.

## Data

| Dataset | Method | Lines in file | Mapped to ModelID | ARID1A | EP300 | PDS5B | SMARCA4 | STAG2 | CREBBP |
|---|---|---|---|---|---|---|---|---|---|
| ProCan (Gonçalves 2022) | DIA-MS | 948 | 947 | yes | **absent** | yes | yes | yes | sparse (10% of wt lines) |
| CCLE (Nusinow 2020) | TMT | 375 | 375 | yes | yes | yes | yes | yes | yes |

Protein z-scores are relative to wild-type lines of the same dataset.

## P1 (primary, as pre-specified): protein in status 2 vs status 1

| Dataset | Gene | n status 1 / 2 with protein | mean z, status 1 | mean z, status 2 | one-sided p |
|---|---|---|---|---|---|
| ProCan | ARID1A | 27 / 9 | −0.47 | −1.83 | 0.08 |
| ProCan | SMARCA4 | 8 / 12 | −0.97 | −1.19 | 0.25 |
| CCLE | ARID1A | 26 / 22 | −1.06 | −3.75 | 3e−15 |
| CCLE | EP300 | 17 / 7 | −0.08 | −3.12 | 2e−4 |
| CCLE | SMARCA4 | 5 / 18 | +0.09 | −3.00 | 8e−6 |
| CCLE | PDS5B | 8 / 7 | −1.28 | −1.71 | 0.25 |
| CCLE | CREBBP | 13 / 5 | −0.11 | −0.80 | 0.13 |

- ProCan: only 2 genes analysable, pooled −1.01 [−2.30, 0.29]. Pre-specified reading
  ("≥ 4 genes, pooled CI < 0") **not met**.
- CCLE (replication): pooled −2.05 [−2.50, −1.60]; bi − mono pooled −3.45 [−3.88, −3.01] over 4 genes.
- Note added 2026-12-25 (post hoc, `results/paralog_checks/CHECKS_RESULTS.md`): the CCLE genes differ strongly
  (I² = 82%). The drop is about 3 SD and significant for ARID1A, EP300 and SMARCA4, and small and not significant
  for PDS5B and CREBBP (table above); a random-effects summary gives −1.94 [−3.62, −0.27].

## Why ProCan fails: lost proteins are not detected (P4, exploratory test)

Missing protein value among lines in the dataset:

| Gene | status 0 | status 1 | status 2 | Fisher p, 2 vs 0 | 2 vs 1 |
|---|---|---|---|---|---|
| ARID1A | 2/431 | 10/37 | 20/29 | 5e−26 | 7e−4 |
| PDS5B | 5/474 | 0/15 | 6/8 | 8e−10 | 3e−4 |
| SMARCA4 | 3/463 | 0/8 | 14/26 | 1e−17 | 0.007 |
| STAG2 | 17/484 | 3/6 | 7/7 | 3e−10 | 0.07 |

In DIA-MS a protein that is gone is simply not detected; the plan drops missing values, so the lines with the
strongest loss leave the ProCan analysis. TMT (CCLE) reports a value for every line, so the loss is visible there.
Both datasets point the same way: status 2 means little or no protein of A.

## P2: lines with several unphased variants

CCLE position between mono (0) and bi (1): ARID1A 0.80, EP300 0.25, PDS5B −0.01 (small n, no intervals claimed).
In ARID1A these lines have lost the protein like homozygous lines; in EP300 and PDS5B they keep more of it.
Consistent with Z2: a mix whose share of true biallelic loss differs by gene.

## P3: does protein add to status for the dependency?

Adding protein z to `effect_B ~ status + expression_A + lineage` barely changes β(status 2) (e.g. CCLE ARID1A
−0.48 → −0.43) and the protein coefficient is near 0 in all six fits. Status 2 already carries the information
that protein loss would add.

## Conclusions

1. Status-2 lines have lost most or all of the protein of A: in TMT data as a 3-SD drop for ARID1A, EP300 and
   SMARCA4, in DIA data as non-detection in 54–100% of status-2 lines versus ≤ 4% of wild-type lines.
2. The pre-specified primary test in ProCan did not pass, because of how DIA handles absent proteins; this is a
   property of the measurement, and the replication set and the missingness pattern both support the reading.
3. Protein does not improve on status for predicting the dependency: status 2 is already a good proxy for
   "no protein of A".

## Limitations

- Lines with both proteomics and CRISPR data are fewer than in the benchmark; status-2 groups are 2–22 lines.
- EP300 cannot be checked in ProCan; STAG2 and PDS5B have very few mutant lines in CCLE.
- The missingness test was added after the run (exploratory).
- Proteomics measures total protein; a truncated but stable fragment would be counted as present.
