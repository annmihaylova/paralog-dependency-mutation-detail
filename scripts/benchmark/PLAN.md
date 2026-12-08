# Paralog benchmark: analysis plan

Fixed on 2026-12-01, before the DepMap data for any new pair was loaded.
Changes after that date go to "Deviations" at the end, with the date and the reason.

## What was already known when the plan was written

The four-pair analysis (ARID1A→ARID1B, SMARCA4→SMARCA2, STAG2→STAG1, CREBBP→EP300) had been run and reviewed
(`results/final_mutation_biomarkers/`, review of 2026-11-26). Its result motivated this benchmark:
category 2 and paralog expression carried most of the information, and copy number and variant detail added
nothing detectable. No other pair had been looked at.

## Question

Across human paralog pairs, how much does each layer of mutation annotation of gene A add to predicting
CRISPR dependency on its paralog B, beyond a binary damaging-mutation call? Is the pattern seen in four
well-known pairs general, and is it specific to paralogs?

## Data

- DepMap Public 26Q3 only: `Model.csv`, `CRISPRGeneEffect.csv`, `OmicsSomaticMutationsMatrixDamaging.csv`,
  `OmicsSomaticMutations.csv`, `OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv`, `OmicsCNGeneWGS.csv`.
- Paralog pairs: Ensembl 111 human protein-coding paralogs with sequence identity and family features,
  from Dennler & Ryan (2025, NAR Genomics and Bioinformatics, doi:10.1093/nargab/lqaf051),
  file `data/ens111_human_allFeatures.csv` in github.com/cancergenetics/paralog_seq_similarity.
  Synthetic-lethality labels from combinatorial screens: `data/ens111_human_SL.csv` in the same repository.
- Genes are matched between sources by Entrez ID (DepMap columns are `SYMBOL (Entrez)`).

## Pair universe

1. Paralog pairs with `min_sequence_identity >= 0.20` (the threshold used by De Kegel et al. 2021).
   No family-size cap: SMARCA2/SMARCA4 is in a family of 31.
2. Each pair is used in both directions (A→B and B→A) as two ordered pairs.
3. Cohort for every pair: lines with CRISPR effect of B, damaging status of A, expression of A,
   copy number of A, and OncotreeLineage; default entries only (`IsDefaultEntryForModel == "Yes"`).
   Mutant lines without variant details and status-0 lines with LikelyLoF variants are excluded, as in step 01.
4. Eligible ordered pair: at least 10 lines with status 1 and at least 10 lines with status 2 of gene A
   in its cohort, and B present in `CRISPRGeneEffect.csv` and the expression matrix.
5. If the number of eligible ordered pairs makes the CV step longer than ~6 h on the available machine,
   CV is restricted to pairs with `min_sequence_identity >= 0.30`; the association step still covers all.

## Negative controls

For every gene A with at least one eligible pair: 5 random target genes B' that are not Ensembl paralogs
of A at any identity. B' are sampled from genes with a CRISPR effect, matched to the paralog targets by decile
of the across-line SD of gene effect (seed 20261201). Controls go through exactly the same steps.

## Features (same definitions as `scripts/research/01_prepare_features.R`)

status (0/1/2 from the damaging matrix), binary = status > 0, copy_number_A, max_vaf, n_lof,
n_truncating, n_splice, expression_A, expression_B, lineage_group (OncotreeLineage, < 15 lines → Other,
computed within each cohort).

## Step 1: association (all eligible pairs)

`effect ~ factor(status) + expression_A + lineage_group`, cluster-robust SE by PatientID (HC1).
Report β(status 1), β(status 2) and, from `effect ~ binary + expression_A + lineage_group`, β(binary).
BH within paralog pairs and separately within controls.
**Signal pairs**: paralog pairs with q(β binary) < 0.05 and β binary < 0.

## Step 2: prediction ladder (patient-grouped nested CV)

Ridge (glmnet, alpha = 0), λ chosen by 5-fold inner CV inside each training fold; 3 repeats × 5 outer folds,
folds grouped by PatientID and stratified by the patient's maximum status; the same folds for all models of a pair.

| Model | Predictors |
|---|---|
| K | expression_A + lineage_group |
| A | K + binary |
| B | K + status (0/1/2) |
| C | B + copy_number_A |
| D | C + max_vaf + n_lof + n_truncating + n_splice |
| E | B + expression_B |
| F | E + binary × expression_B |

Metric: out-of-fold RMSE on mutant lines (status > 0), averaged over repeats. Gains (positive = better):
G_signal = K→A, G_category = A→B, G_CN = B→C, G_variant = C→D, G_paralog_expr = B→E, G_interaction = E→F.
Also reported on all lines, and out-of-fold R² among mutants (1 − MSE / variance of mutant effect).

Per-pair uncertainty: patient bootstrap of the gain on pooled OOF predictions (500 reps).

## Step 3: meta-analysis across pairs (primary results)

Pairs share genes and cell lines, so uncertainty across pairs is estimated by a cluster bootstrap over
gene A (2000 reps): resample genes A with replacement and take all their pairs.

Primary hypotheses (signal pairs):
- H1: median G_category > 0.
- H2: G_variant is practically zero: the upper 95% bound of the median is below 0.005 effect units.
- H3: median G_paralog_expr > 0.
- H4: G_category and G_paralog_expr are larger in signal paralog pairs than in controls for the same genes A
  (difference of medians, cluster bootstrap over gene A).

Secondary (descriptive): the same summaries for all eligible paralog pairs; association of gains with
sequence identity, closest-paralog status, WGD, same complex and the screen SL label; fraction of pairs whose
per-pair gain interval excludes 0; R² among mutants for the best model.

## What would change the conclusions of the four-pair analysis

- If H2 fails (variant detail adds > 0.005 in the median signal pair), the four-pair "no added value" result
  does not generalise.
- If G_category and G_paralog_expr are as large in controls as in paralog pairs, the gains reflect general
  properties of mutant lines (for example hypermutation), not paralog buffering.

## Deviations

1. **2026-12-01, technical, before any result was seen.** To move the data off the laptop, three raw files
   were pre-filtered there: `OmicsSomaticMutations.csv` to LikelyLoF rows (the pipeline keeps only those anyway),
   `OmicsCNGeneWGS.csv` to the 98 genes with ≥ 10 status-1 and ≥ 10 status-2 default entries in the damaging
   matrix (a superset of every possible gene A), and `CRISPRGeneEffect.csv` was gzipped unchanged.
   The analysis code reads the files the same way; full raw files give identical inputs.
2. **2026-12-01, observation, not a change.** Only 33 genes A pass the ≥ 10 / ≥ 10 rule in 26Q3, giving
   136 ordered paralog pairs and 165 controls. The universe is dominated by tumour suppressors and by a few
   large families (CDH1, CDH11, HLA-A, DNAH9 contribute 70 pairs). The cluster bootstrap over gene A is
   therefore based on few clusters; this is reported as a limitation, the thresholds are not changed.
3. **2026-12-01, after the primary results were seen.** The primary run found only 5 signal pairs, so the
   cross-pair CIs are wide. An exploratory sensitivity run with ≥ 5 status-1 and ≥ 5 status-2 lines
   (`results/paralog_benchmark_min5/`, same code, `BENCH_MIN1=5 BENCH_MIN2=5`) was added. It is reported as
   exploratory and does not replace the pre-specified analysis. Its copy-number input was pre-filtered on the
   laptop the same way, to the 312 genes with ≥ 5 / ≥ 5 default entries.
