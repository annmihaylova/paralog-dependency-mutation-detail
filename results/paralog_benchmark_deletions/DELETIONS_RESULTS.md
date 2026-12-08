# Deletion-aware paralog benchmark: results (DepMap Public 26Q3)

Plan: `scripts/benchmark/PLAN_deletions.md` (one deviation: chromosome-Y genes reported separately).
Code: `scripts/benchmark/D00–D04`. Run on 2026-12-02.

## What changed

Homozygous deletions (HD: relative CN < 0.3, gene-level expression check as in De Kegel et al. 2021) were added
as a second way to lose gene A. 716 genes have confident HD calls. Genes A with ≥ 10 complete-loss lines
(status 2 or HD): 192 → 1664 ordered paralog pairs analysed (132 dropped after removing lines where B is deleted),
931 controls.

## Signal pairs (β complete loss < 0, BH q < 0.05)

| Pair | partial / complete mut / HD | β complete | q | In mutation-only run | Comment |
|---|---|---|---|---|---|
| EP300 → CREBBP | 55 / 18 / 0 | −1.09 | < 1e−4 | signal | no HD |
| ARID1A → ARID1B | 71 / 68 / 0 | −0.39 | < 1e−4 | signal | no HD |
| PDS5B → PDS5A | 26 / 15 / 0 | −0.98 | < 1e−4 | signal | no HD |
| STAG2 → STAG1 | 14 / 15 / 1 | −0.76 | < 1e−4 | signal | one HD line, which behaves unlike the mutants |
| SMARCA4 → SMARCA2 | 20 / 42 / 0 | −0.33 | 0.001 | signal | no HD |
| ACOT1 → ACOT2 | 0 / 0 / 515 | −0.04 | 0.003 | not tested | deleted in 42% of lines; tiny effect |
| APOBEC3B → APOBEC3A | 2 / 1 / 97 | −0.06 | 0.007 | not tested | common germline deletion polymorphism; tiny effect |
| ARAF → RAF1 | 5 / 1 / 13 | −0.40 (HD: −0.43) | 0.020 | not tested | only new deletion-driven candidate of sizeable effect |
| CREBBP → EP300 | 51 / 14 / 0 | −0.51 | 0.023 | q = 0.07 | passes only because the BH family changed |
| SLC35A2 → SLC35A4 | 0 / 0 / 10 | −0.09 | 0.042 | not tested | small effect |

- 0 of 931 controls show a negative signal (2 show a positive one).
- DDX3Y → DDX3X (chromosome Y, 863 "HD" lines): β −0.21, p = 0.004, q = 0.08, just below the threshold.
- 58 paralog pairs show a significant **positive** association (loss of A → weaker effect of B); 44 of them
  are interferon genes of the 9p21 cluster. These genes are co-deleted with their neighbours, so the likely
  explanation is a CRISPR copy-number artefact in partly deleted DNA, not biology. Removing only lines with a
  confident HD of B does not remove it.

## Prediction ladder (altered lines)

| Set | Mutation 0/1/2 (K→M) | Deletions as loss (M→L3) | HD as own level (L3→L4) | Expression of B (L3→E) |
|---|---|---|---|---|
| 10 signal pairs | 0.044 [0.000, 0.218] | 0.000 [0.000, 0.006] | 0.000 [0.000, 0.003] | 0.008 [0.0002, 0.012] |
| 4 signal pairs with ≥ 3 HD lines | 0.000 | 0.007 [0.0007, 0.081] | 0.000 | 0.000 |
| 50 controls of the same genes A | 0.000 | 0.000 | 0.000 | 0.000 |

ARAF → RAF1: adding deletions raises R² among altered lines from −0.29 to 0.08 (gain 0.081, per-pair 95%
interval [−0.011, 0.146]; 0.107 on the HD lines themselves).

## Answers to the pre-specified questions

- Q1: 10 signal pairs instead of 5; 0 controls. The 5 new ones are 3 small-effect deletion pairs (two of them
  driven by very common deletions), one sizeable candidate (ARAF → RAF1) and CREBBP → EP300, which crossed the
  BH threshold for a reason unrelated to deletions.
- Q2: deletions add information only in the pairs driven by deletions (median 0.007 in 4 pairs); in the
  classic mutation pairs these genes have no confident HD, so nothing changes.
- Q3: not testable. No signal pair has ≥ 3 lines with both a complete-loss mutation and an HD.
- Q4: paralog expression again adds a small gain (median 0.008).

## Limitations

HD calls depend on one CN threshold; very frequent "HD" (chromosome Y, ACOT1, APOBEC3B) is not tumour loss;
co-deletion artefacts produce strong positive associations; same-data selection; no independent dataset.
