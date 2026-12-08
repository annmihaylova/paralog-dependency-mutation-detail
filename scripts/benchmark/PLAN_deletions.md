# Paralog benchmark with deletions: analysis plan

Fixed on 2026-12-01, before homozygous deletions were called or any deletion-aware result was seen.
Already known: the mutation-only benchmark (`PLAN.md`, `results/paralog_benchmark/`), which found 5 signal pairs.
Changes after this date go to "Deviations".

## Question

Gene A can be lost by a damaging mutation or by a homozygous deletion (HD). The mutation-only benchmark
counted HD lines as intact. Does counting HD as loss (1) reveal more paralog pairs with a loss-linked
dependency, and (2) improve prediction of paralog dependency beyond mutation status and expression of A?
Is an HD equivalent to mutation category 2?

## Homozygous deletion calls

- `OmicsCNGeneWGS.csv` is linear-scale relative copy number (DepMap 26Q3 README).
- HD: relative CN < 0.3 in the default entry of the model. This is the CN part of DepMap's own LoF rule
  in the 26Q3 README ("WGS-based relative CN < 0.3").
- Gene-level confidence, as in De Kegel et al. 2021 (`03_process_copy_number.ipynb`): a gene keeps its HD
  calls only if it has HDs in ≥ 3 lines and its expression is lower in HD lines than in the other lines
  (Student t-test, t < 0, p < 0.05). HD calls of other genes are dropped.

## Categories of gene A in each line

| Category | Rule |
|---|---|
| intact | status 0 and no HD |
| partial | status 1 and no HD |
| complete_mut | status 2 and no HD |
| HD | confident HD (whatever the mutation status) |

`loss3` = intact / partial / complete (complete = complete_mut or HD).
Mutation-only status (`mut3`) = 0/1/2 from the damaging matrix, ignoring HD (as in the first benchmark).

## Cohort and pairs

- Lines with CRISPR effect of B, damaging status and expression of A, relative CN of A, and OncotreeLineage.
  Status-0 lines with LikelyLoF variants are excluded, as before. Variant details are not needed.
- Lines where gene B itself has a confident HD are excluded from that pair (B cannot be a dependency there).
- Same paralog universe as `PLAN.md` (Ensembl 111, identity ≥ 0.20, both directions).
- Eligible ordered pair: ≥ 10 lines with complete loss of A (complete_mut + HD) in the pair cohort.
- Controls: 5 matched non-paralog targets per gene A, same rule as `PLAN.md`, new seed 20261202.

## Association

`effect ~ loss3 + expression_A + lineage_group`, cluster-robust SE by patient.
Signal pair: β(complete) < 0 and BH q < 0.05 (BH within paralogs; controls separately).
Also `effect ~ cat4 + expression_A + lineage_group` to compare β(HD) with β(complete_mut).

## Prediction ladder

Ridge, patient-grouped nested CV, 3 repeats × 5 folds, same code as the first benchmark.

| Model | Predictors |
|---|---|
| K | expression_A + lineage_group |
| M | K + mut3 (mutation-only 0/1/2) |
| L3 | K + loss3 |
| L4 | K + cat4 |
| E | L3 + expression_B |

Gains on altered lines (partial, complete_mut or HD): G_mut = K→M, G_deletion = M→L3,
G_HD_separate = L3→L4, G_paralog_expr = L3→E. RMSE on HD lines alone is reported too.
expression_A is in every model, so G_deletion is information beyond the low expression of deleted genes.

## Primary questions (signal pairs; median and 95% cluster bootstrap over genes A)

- Q1: how many paralog pairs are signal pairs, compared with the 5 of the mutation-only benchmark; how many controls.
- Q2: median G_deletion > 0.
- Q3: HD behaves like complete_mut: median G_HD_separate below 0.005, and β(HD) vs β(complete_mut) per pair.
- Q4: median G_paralog_expr > 0 (replication).

## Deviations

1. **2026-12-01, after building the inputs, before any association or CV result.** HD calls gave 716 confident
   genes, 192 genes A and 1772 ordered paralog pairs. Eight genes A have "HD" in > 70% of lines
   (KDM5D, NLGN4Y, UTY, USP9Y, AMELY, DDX3Y, TBL1Y, SRY): these are chromosome-Y genes, absent in female lines
   and in male lines that lost Y, so their "loss" is mostly sex or Y loss, not a tumour deletion. They stay in
   the run but are reported as a separate group (`chrY_like`: HD in > 50% of lines), and the primary summaries
   are given with and without them. Same technical note as before: HD calls were computed on the laptop from the
   full `OmicsCNGeneWGS.csv` (relative CN < 0.3, default entries) and only the calls were transferred.
