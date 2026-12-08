# Zygosity of gene-A loss: analysis plan

Fixed on 2026-12-02, after looking at the mutation annotation of genes A (genotype, phase, allele fraction) and
before relating any of it to the dependency on gene B. Changes after that go to "Deviations", with date and reason.

## Why

The benchmark (`PLAN.md`) and its RNAi check (`PLAN_rnai.md`) found that DepMap status 2 carries the paralog
dependency and status 1 adds little. Status 2 is defined only by the summed allele fraction of all damaging
variants of a gene (> 0.95). It is read as "both copies lost", but this was never checked.

What was seen in the annotation before writing this plan (LikelyLoF variants of the 6 genes A of the signal and
near-signal pairs, default entries; no dependency data looked at):
- `GT` is `1|1` exactly when AF ≥ 0.90, so it is not independent of AF.
- Status 2 is a mix: a single variant with AF ≥ 0.90 (most), ≥ 2 heterozygous variants whose AFs add up to
  > 0.95 without phase information, and ≥ 2 variants phased onto the same haplotype (cis).
- Some status-1 lines carry a variant with AF 0.90–0.95, which the genotype calls homozygous.
- Several multi-variant lines recur across genes, which suggests hypermutated (MSI) lines.

## Question

Is the dependency on B carried by biallelic loss of A, and does a zygosity-based class of A predict the
dependency better than DepMap status 0/1/2?

## Data

DepMap Public 26Q3 only. `OmicsSomaticMutations.csv` (LikelyLoF, default entries; AF, GT, PS),
`OmicsSomaticMutationsMatrixDamaging.csv` (status), `OmicsCNGeneWGS.csv` (relative CN of A),
`OmicsGlobalSignatures.csv` (MSIScore, default entries), expression and CRISPR effect as before.
RNAi (DEMETER2) as in `PLAN_rnai.md` for the replication part.

## Zygosity classes of gene A (per cell line, from its LikelyLoF variants)

Precedence from top to bottom:

| Class | Rule | Group |
|---|---|---|
| hom | any variant with GT `1\|1` (AF ≥ 0.90) | bi |
| trans | ≥ 2 variants phased on opposite haplotypes of the same phase set | bi |
| multi_unphased | ≥ 2 variants, no phase evidence of cis for all of them | possible_bi |
| multi_cis | ≥ 2 variants, all on the same haplotype of one phase set | mono |
| het | 1 variant, 0.30 ≤ AF < 0.90 | mono |
| subclonal | all variants AF < 0.30 | mono |
| wt | status 0 and no LikelyLoF variant | wt |

The step-01 rules stay: status-0 lines with LikelyLoF variants are excluded; status comes from the damaging
matrix. The agreement between the matrix status and the summed AF of the LikelyLoF variants is reported.
Variable `zyg` = wt / mono / possible_bi / bi.

## Pairs

Primary: the 5 CRISPR signal pairs of `PLAN.md`. Secondary: all 130 paralog pairs and 157 controls of the
benchmark (for the CV comparison and its null). RNAi: the 3 signal pairs testable in `PLAN_rnai.md`.

## Analyses

Association: `effect ~ zyg + expression_A + lineage_group`, cluster-robust SE by PatientID (HC1); levels with
< 3 lines in a pair are not estimated.

- Z1, biallelic carries the dependency: per signal pair, one-sided test β(bi) < β(mono).
  Summary across pairs: inverse-variance weighted mean of β(bi) − β(mono) (pairs share cell lines, so this is
  descriptive), and the count of pairs with p < 0.05.
- Z2, where do the multi-variant status-2 lines sit: per pair, position of β(possible_bi) between β(mono) (0)
  and β(bi) (1), with a patient bootstrap interval (500). Pooled the same way as Z1. Descriptive.
- Z3, lines DepMap calls status 1 but with a homozygous genotype (AF 0.90–0.95), and lines DepMap calls status 2
  but with all variants in cis: listed with their effect of B and the pair's mean effect in status-1 and
  status-2 lines. Too few for a test; descriptive.
- Z4, prediction: in the same nested CV as `PLAN.md` (models K, A, B, E plus Z = `zyg` + expression_A +
  lineage, and ZE = Z + expression_B), gain G_zyg = RMSE(B) − RMSE(Z) on mutant lines, per pair with patient
  bootstrap, median over signal pairs with cluster bootstrap over gene A; same for all paralog pairs and controls.
- Z5, MSI: repeat Z1 (a) with MSIScore as a covariate and (b) without lines with MSIScore ≥ 20
  (MSIsensor2's usual MSI-high cut-off). Lines without MSIScore are kept in (b) and dropped in (a).
- Z6, mechanism (descriptive): expression of A (NMD readout) and relative CN of A by zygosity class, pooled over
  the 6 genes A; expected lower expression in bi than in mono if the truncating variants trigger NMD.
- Z7, RNAi: Z1 and Z2 in the 3 RNAi-testable signal pairs.

Pre-specified reading:
- "Dependency follows biallelic loss" if β(bi) < β(mono) with p < 0.05 in ≥ 4 of 5 signal pairs and the
  pooled difference is negative with a 95% interval excluding 0.
- "Zygosity classes predict better than DepMap status" if the median G_zyg over signal pairs is > 0 with a
  cluster-bootstrap interval excluding 0. If G_zyg is ≈ 0, the classes are a re-description of status 2, which is
  also a useful answer: status 2 is then a good proxy for biallelic loss.
- Z5: the conclusion holds if the pooled Z1 difference keeps its sign and stays outside 0 in (a) and (b).

Seed 20261204.

## Deviations

1. **2026-12-02, observation after the run, not a change.** The pre-plan look at the annotation recomputed status
   from the summed AF myself. Against the real damaging matrix there are no status-1 lines with a homozygous
   genotype (the matrix puts single variants with AF 0.90–0.95 into status 2), and no status-2 lines with all
   variants in cis among the signal genes A. Z3 is therefore empty; nothing else changes.
2. **2026-12-02, output fix.** Per-pair bootstrap intervals of G_zyg were computed but written to the table before
   being merged; the table is now written after the merge. No number changed.
