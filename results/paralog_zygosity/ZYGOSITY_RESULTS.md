# Zygosity of gene-A loss: results

Plan fixed before the dependency data were looked at: `scripts/benchmark/PLAN_zygosity.md` (two logged notes).
Code: `scripts/benchmark/Z00–Z04`, `run_zygosity.R`. Run on 2026-12-02. DepMap Public 26Q3; RNAi as in
`results/paralog_rnai/`.

## What status 2 is made of

Genes A of the benchmark, mutant lines (`Z01_status_vs_zygosity_all_genes.csv`):

| DepMap status | hom (AF ≥ 0.9) | ≥ 2 variants, unphased | ≥ 2 variants, cis | trans | het | subclonal |
|---|---|---|---|---|---|---|
| 1 | 0 | 104 | 23 | 1 | 682 | 143 |
| 2 | 1463 | 224 | 11 | 3 | 0 | 0 |

- `GT` is `1|1` exactly when AF ≥ 0.90, so the genotype adds no information beyond AF.
- The damaging matrix effectively uses AF ≈ 0.9 for single variants: single variants with AF 0.90–0.95 are in
  status 2 (e.g. 9 of 15 STAG2 status-2 lines). No status-1 line has a homozygous variant.
- About 13% of status-2 lines reach it only by adding up two or more heterozygous variants with unknown phase.
- Phase information is rare (about 5% of variants), so cis/trans can almost never be decided; only 4 lines are
  "trans".

## Z1: the dependency follows biallelic loss

`effect ~ zyg + expression_A + lineage`, cluster-robust SE by patient. Difference to wild type, CRISPR:

| Pair | mono (n) | possible bi (n) | bi (n) | one-sided p, bi < mono |
|---|---|---|---|---|
| ARID1A → ARID1B | −0.10 (63) | −0.30 (38) | −0.46 (38) | 3e−6 |
| EP300 → CREBBP | −0.04 (53) | −0.82 (9) | −1.18 (11) | 7e−14 |
| PDS5B → PDS5A | −0.14 (24) | −0.79 (11) | −1.25 (6) | 4e−5 |
| SMARCA4 → SMARCA2 | +0.04 (20) | −0.01 (4) | −0.37 (38) | 4e−4 |
| STAG2 → STAG1 | −0.26 (14) | — (0) | −0.86 (15) | 4e−4 |

- 5 of 5 pairs; pooled bi − mono −0.53 [−0.63, −0.42]. Pre-specified reading **met**.
- MSI: with MSIScore as covariate −0.53 [−0.64, −0.42]; without MSI-high lines −0.46 [−0.59, −0.32]. **Holds.**
- RNAi (3 testable pairs): bi − mono pooled −0.33 [−0.43, −0.22]; p < 0.05 in all 3
  (ARID1A −0.56, EP300 −0.22, SMARCA4 −0.27).

Note added 2026-12-25 (post hoc, `results/paralog_checks/CHECKS_RESULTS.md`):
- The pooled values above are inverse-variance means that assume one common difference. The pairs differ strongly
  (I² = 85%); a random-effects summary gives −0.69 [−1.16, −0.22] for CRISPR and −0.35 [−0.84, 0.14] for RNAi.
  The per-pair rows carry the result; the pooled number should not be quoted alone.
- "Without MSI-high lines" pools 4 pairs: PDS5B → PDS5A has no estimate there (31 of its 41 mutant lines are
  MSI-high), so for this pair only the MSIScore covariate model addresses MSI.
- The one-sided p-values use HC1 cluster-robust errors, which are too small when a group has few lines
  (about 10% of random controls reach nominal p < 0.05 in the benchmark).

## Z2: lines with several unphased variants sit in between

Position of "possible bi" on the mono (0) → bi (1) scale, patient bootstrap:
ARID1A 0.55 [0.14, 1.08], EP300 0.68 [0.30, 1.19], PDS5B 0.58 [0.30, 1.16], SMARCA4 0.14 [−0.75, 0.47];
RNAi ARID1A 0.75 [0.39, 1.23]. Consistent with a mix of true compound heterozygotes (trans) and variants on
one allele; the data cannot separate them.

## Z4: zygosity classes do not predict better than DepMap status

| Group | median G_zyg = RMSE(status) − RMSE(zygosity), 95% cluster CI |
|---|---|
| signal pairs (5) | 0.005 [−0.009, 0.010] |
| other paralog pairs (125) | 0.000 |
| controls (157) | 0.000 |

Pre-specified reading "zygosity predicts better": **not met**. As the plan anticipated, this means status 2 is
already a good proxy for biallelic loss: it is mostly homozygous variants plus a minority of possible compound
heterozygotes, and the refined classes re-describe it.

## Z6: expression and copy number of A (6 genes, z-score vs wild-type lines)

| Class | n | mean expression z | median relative CN | CN < 0.75 |
|---|---|---|---|---|
| wt | 6875 | 0.00 | 0.98 | 22% |
| subclonal | 39 | +0.16 | 1.04 | 5% |
| het | 181 | −0.03 | 1.05 | 8% |
| multi_unphased | 73 | −0.07 | 1.04 | 1% |
| hom | 113 | −1.38 | 0.86 | 29% |

- Homozygous truncating variants go with much lower mRNA of A, as expected under NMD; heterozygous ones do not.
- Lines with several unphased variants have normal expression on average — another hint that many of them keep
  a functional allele.
- Most hom lines have no copy loss of A (copy-neutral LOH or, for X-linked STAG2, a single X); about 29% show a
  deletion of the other copy.

## Conclusions

1. The paralog dependency is carried by biallelic loss of A, in every signal pair, in CRISPR and in RNAi, and not
   explained by MSI.
2. DepMap status 2 is a good practical proxy for that: refining it by genotype and phase gives no better prediction.
3. The weakest part of status 2 is lines with several heterozygous variants of unknown phase; they show an
   intermediate dependency and normal expression of A.

## Limitations

- "Biallelic" is inferred from allele fraction; there is no allele-specific copy number or long-read phasing.
- Phase is known for few variants, so trans and cis are almost never separable.
- STAG2 is on chromosome X: in male lines one mutation is complete loss, so "hom" mixes LOH and hemizygosity.
- Pooled estimates treat pairs as independent although they share cell lines; per-pair results carry the claim.
