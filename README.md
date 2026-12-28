# Paralog dependency in DepMap follows complete loss of gene A

Analysis of DepMap Public 26Q3 data in R.

Some cancer cell lines lose gene A and then depend on its paralog, gene B (for example ARID1A → ARID1B). These dependencies are usually predicted from a binary "gene A is mutated" call. This project asks what in the mutation of gene A actually carries the dependency, and how much more than the binary call is worth knowing.

Main result: in the five pairs where a mutation-linked paralog dependency is found, the dependency sits in lines that have **no intact copy of gene A left**: both copies carry loss-of-function (LoF) variants, or, for X-linked STAG2, the only copy in a male line does. Lines with a single heterozygous LoF variant are much closer to wild type (with an exception for STAG2, see [Limitations](#limitations)). DepMap's damaging-mutation category 2 is a good practical proxy for complete loss. This is partly true by construction: DepMap assigns category 2 when the allele fractions of the damaging variants of a gene add up to more than 0.95. In CCLE proteomics, category-2 lines show a large drop of the protein of A (about 3 SD) for three of the five genes that could be analysed. The block of variant-level details beyond the category (allele fraction, counts of LoF variants, copy number of A) adds no consistent gain.

**What is new and what is not.** None of the paralog pairs is new. Splitting DepMap cell lines by zygosity of a gene is not new either: the GRETTA package (Takemon & Marra 2023) groups lines into homozygous and heterozygous loss and uses ARID1A → ARID1B as its example. The contribution here is the comparison itself: mono- against biallelic LoF, across all testable paralog pairs with random controls, with an RNAi replication and a protein check. The earlier systematic paralog study in cell lines did not report mono- and biallelic mutations separately (De Kegel et al. 2021), and the large zygosity study in patient tumours has no dependency data (Zucker et al. 2025).

**Scope of the claim.** It concerns dependencies linked to LoF mutations, in these five pairs. It does not say that paralog dependencies need complete loss in general: dependencies after loss of one copy are published (MAGOH → MAGOHB, Viswanathan et al. 2018; VPS4B → VPS4A, Neggers et al. 2020). This is exploratory secondary-data analysis; all results are associations.

![Dependency on the paralog by zygosity of gene-A loss, in CRISPR and RNAi screens](results/paralog_zygosity/figures/Z_Figure_1_zygosity_effects.png)

*Difference in the effect of losing gene B versus wild-type lines, by zygosity of the gene-A loss. More negative means stronger dependency; numbers are cell lines.*

## Main results

Numbers are copied from the result files in `results/`; each section names its file.

### 1. Mutation-linked paralog dependencies are rare and are known pairs

`results/paralog_benchmark/BENCHMARK_RESULTS.md`

- Universe: Ensembl 111 paralog pairs (sequence identity ≥ 0.20, both directions). Gene A needs ≥ 10 lines with DepMap status 1 and ≥ 10 with status 2: 33 genes A, 130 analysed paralog pairs, 157 matched random gene pairs as controls.
- Signal pairs (β of binary mutation < 0, BH q < 0.05): **ARID1A → ARID1B, STAG2 → STAG1, EP300 → CREBBP, PDS5B → PDS5A, SMARCA4 → SMARCA2**. All five are known synthetic-lethal pairs. Controls: 0 of 157. CREBBP → EP300 just misses (q = 0.07).
- The universe is narrow. The 33 genes A are mostly tumour suppressors and a few large families of long genes (CDH1, CDH11, HLA-A and DNAH9 give 68 of the 130 pairs). Only 7 of the 130 pairs carry a synthetic-lethal label from combinatorial screens, and 5 of these 7 are the signal pairs. "5 of 130" is therefore not an estimate of how common paralog synthetic lethality is.
- With relaxed thresholds (≥ 5 / ≥ 5 lines; 414 pairs) there are again 5 signal pairs: four of the same (SMARCA4 → SMARCA2 drops out under the larger BH family) and one weak candidate, RBM10 → RBM5. Controls: 1 of 421.
- The p-values are too optimistic: 9.6% of the random controls reach nominal p < 0.05 (`results/paralog_checks/CHECKS_RESULTS.md`). The four strongest signal pairs (q ≤ 3e−4) do not depend on this; SMARCA4 → SMARCA2 (q = 0.035) is the weakest.
- Adding homozygous deletions as a second route to loss of A (`results/paralog_benchmark_deletions/`) gives 10 signal pairs. The extra ones are small-effect pairs driven by very common deletions, plus one sizeable candidate, ARAF → RAF1, which is **not** supported by RNAi.

### 2. The dependency sits in category 2, not in "any mutation"

Same file, prediction ladder on mutant lines with patient-grouped nested cross-validation. Gains are reductions in out-of-fold RMSE; medians over the 5 signal pairs with 95% cluster-bootstrap intervals over genes A.

| Information added | Median gain | 95% CI |
|---|---|---|
| DepMap category 0/1/2 instead of binary call | 0.065 | [0.022, 0.189] |
| Copy number of A | 0.000 | [−0.002, 0.001] |
| Allele fraction + LoF variant counts | 0.000 | [−0.016, 0.022] |
| Expression of gene B | 0.013 | [0.003, 0.026] |

In non-signal paralog pairs and in controls all gains are ≈ 0.

- Per pair, the category gain has an interval above 0 in 3 of the 5 signal pairs (ARID1A, EP300, PDS5B); for STAG2 and SMARCA4 it is positive with an interval that includes 0.
- Variant detail: the pre-specified test "practically zero" (upper bound below 0.005) was **not passed**. The interval is too wide to show absence, so the result is "no consistent gain", not "no gain". In the four-pair analysis the maximum allele fraction alone gives a small gain in all four pairs (0.011–0.029 on mutant lines, none passing BH; `results/final_mutation_biomarkers/tables/15_expression_threshold_gains.csv`). This is expected if allele fraction separates one homozygous variant from several heterozygous ones inside category 2.
- With relaxed thresholds the category gain can no longer be told from 0 (median 0.061 [−0.017, 0.198]); the gain from expression of B stays positive (0.008 [0.0001, 0.019]).
- The best models explain 18–54% of the variance in dependency among mutant lines. Complete loss of A does not guarantee the dependency: a clear dependency (effect ≤ −0.5) is seen in 27 of 68 category-2 lines for ARID1A → ARID1B, 19 of 42 for SMARCA4 → SMARCA2, 14 of 15 for STAG2 → STAG1 and 9 of 14 for CREBBP → EP300, against 7 of 71, 1 of 20, 5 of 14 and 24 of 51 category-1 lines (`results/final_mutation_biomarkers/tables/14_mutant_status_heterogeneity.csv`).

### 3. Complete (biallelic), not monoallelic, loss of A carries the dependency

`results/paralog_zygosity/ZYGOSITY_RESULTS.md`

Zygosity classes from LikelyLoF variants: **bi** = allele fraction ≥ 0.9 or variants in trans; **mono** = heterozygous, subclonal or cis; **possible bi** = ≥ 2 variants with unknown phase. Difference in gene effect of B versus wild-type lines (CRISPR, adjusted for expression of A and lineage):

| Pair | mono (n) | possible bi (n) | bi (n) | one-sided p, bi < mono |
|---|---|---|---|---|
| ARID1A → ARID1B | −0.10 (63) | −0.30 (38) | −0.46 (38) | 3e−6 |
| EP300 → CREBBP | −0.04 (53) | −0.82 (9) | −1.18 (11) | 7e−14 |
| PDS5B → PDS5A | −0.14 (24) | −0.79 (11) | −1.25 (6) | 4e−5 |
| SMARCA4 → SMARCA2 | +0.04 (20) | −0.01 (4) | −0.37 (38) | 4e−4 |
| STAG2 → STAG1 | −0.26 (14) | — (0) | −0.86 (15) | 4e−4 |

- The difference bi − mono is negative in all five pairs, but its size differs between pairs, from −0.35 (ARID1A) to −1.14 (EP300); I² = 85%. The pre-specified inverse-variance mean is −0.53 [−0.63, −0.42]. It assumes one common difference and is dominated by ARID1A; a random-effects summary gives −0.69 [−1.16, −0.22] (post hoc, `results/paralog_checks/`). The per-pair rows carry the result.
- Mono lines are close to wild type but not identical to it (ARID1A −0.10, STAG2 −0.26).
- MSI: with MSIScore as a covariate the mean is unchanged (−0.53). Without MSI-high lines it is −0.46 [−0.59, −0.32] over 4 pairs: PDS5B → PDS5A has no estimate there, because 31 of its 41 mutant lines are MSI-high.
- DepMap status 2 is mostly homozygous variants (1463 line–gene cases) plus ~13% with several unphased heterozygous variants. Zygosity classes do not predict better than status (median gain 0.005 [−0.009, 0.010]; pre-specified reading "zygosity predicts better" **not met**). Given how DepMap defines status 2 (see [Variables](#variables)), this is the expected outcome: the classes largely re-describe the category.
- "bi" for STAG2 is mostly hemizygous loss: 12 of its 15 status-2 lines are male (`results/final_mutation_biomarkers/tables/09_covariate_balance.csv`).
- Homozygous truncating variants go with much lower mRNA of A (mean z −1.38), as expected from nonsense-mediated decay; heterozygous ones do not (−0.03).

### 4. The pattern replicates in RNAi screens

`results/paralog_rnai/RNAI_RESULTS.md` — DEMETER2 combined RNAi (Achilles + DRIVE + Marcotte), with the same 26Q3 predictors.

- 3 of the 5 signal pairs are testable (PDS5A is not in the RNAi data; STAG1 has only 4 STAG2-mutant lines). All 3 replicate the binary association (one-sided Holm p ≤ 0.007); controls 10 of 129 at p < 0.05 (7.8%).
- The size of the binary association is similar to CRISPR for ARID1A → ARID1B and SMARCA4 → SMARCA2 and smaller for EP300 → CREBBP (−0.08 against −0.31; the scales of the two technologies differ).
- β(status 2) < β(status 1) in all 3; in RNAi, status-1 lines are close to wild type. The pre-specified reading "≥ 4 of 5 pairs" cannot be reached with 3 testable pairs and is not claimed.
- Bi − mono: −0.56 (ARID1A), −0.22 (EP300), −0.27 (SMARCA4), each with one-sided p < 0.05; inverse-variance mean −0.33 [−0.43, −0.22]. Three pairs are too few for a summary that allows the pairs to differ (its interval includes 0).

### 5. Status-2 lines have lost the protein of A for three of five genes

`results/paralog_protein/PROTEIN_RESULTS.md`

- CCLE proteomics (TMT), status 2 vs status 1: about −3 SD for ARID1A, EP300 and SMARCA4 (each p ≤ 2e−4); −0.35 SD for PDS5B and −0.74 SD for CREBBP, both not significant. Pre-specified pooled value −2.05 SD [−2.50, −1.60]; the genes differ strongly (I² = 82%).
- CCLE, bi − mono: negative with p < 0.05 in the 4 analysable genes (−1.09 to −5.07 SD), pooled −3.45 SD [−3.88, −3.01].
- ProCan (DIA-MS): the pre-specified primary test **did not pass** (only 2 genes analysable, pooled −1.01 [−2.30, 0.29]). In DIA a lost protein is simply not detected: it is missing in 54–100% of status-2 lines versus ≤ 4% of wild-type lines (exploratory test added after the run).
- Adding protein level to the dependency model does not change the status-2 effect: status 2 already carries that information.

### 6. Post hoc checks of these summaries

`results/paralog_checks/CHECKS_RESULTS.md`, added after a review of the finished analyses and computed only from the result tables: heterogeneity of the pooled differences, calibration of the p-values on the random controls, and the signal pairs under a status-2 rule (CREBBP → EP300 would then be a signal pair, q = 0.013). None of it was pre-specified.

## How the question developed

The project started as a four-pair analysis (ARID1A → ARID1B, SMARCA4 → SMARCA2, STAG2 → STAG1, CREBBP → EP300) asking whether detailed mutation annotation improves prediction over a binary call (`scripts/research/`, `results/final_mutation_biomarkers/`). It found that category 0/1/2 plus expression of gene B carried almost all the information. The evidence there is the consistent direction rather than any single pair: the gain of category over binary is positive in all four pairs, its interval excludes 0 only for ARID1A → ARID1B, and no comparison passes BH (`EXTENDED_RESULTS.md`, "Ladder steps on mutant lines"). The benchmark then extended this to all testable paralog pairs with random controls, and the follow-ups (deletions, RNAi, zygosity, protein) asked why category 2 works.

Each benchmark step has a written analysis plan fixed **before** the corresponding run (`scripts/benchmark/PLAN*.md`), with deviations logged in the plan. The questions themselves were refined after looking at the same DepMap release.

## Data

Raw data are not in the repository. Put files in `data/raw/`. Don't mix DepMap releases.

**DepMap Public 26Q3** ([DepMap portal](https://depmap.org/portal/data_page/)):

- `Model.csv`, `CRISPRGeneEffect.csv`, `OmicsSomaticMutationsMatrixDamaging.csv`, `OmicsSomaticMutations.csv`, `OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv`, `OmicsCNGeneWGS.csv`
- `OmicsGlobalSignatures.csv` (MSI score; zygosity step and covariate checks)
- `CRISPRConfounders.csv` (optional, four-pair covariate checks)

**Other sources:**

- Paralog pairs: `data/external/ens111_paralog_pairs.csv.gz` (included), from Ensembl 111 as prepared by Dennler & Ryan (2025), doi:10.1093/nargab/lqaf051, https://github.com/cancergenetics/paralog_seq_similarity
- RNAi: DEMETER2 combined `gene_effect.csv`, figshare 9170975, saved as `data/raw/RNAi_D2_gene_effect.csv` (md5 95a61941dcfb606d382a4fbd8caaf895)
- ProCan proteomics: `data/raw/Proteomics_20250211.zip` from Cell Model Passports
- CCLE proteomics: `data/raw/protein_quant_current_normalized.csv.gz` (Gygi lab)

Only rows with `IsDefaultEntryForModel == "Yes"` are used; tables are joined by `ModelID`.

To record exactly which files a run used, `Rscript scripts/benchmark/S02_input_manifest.R` writes name, size, date and md5 of every file in `data/raw/` to `data/external/raw_file_manifest.csv`.

Three small files are optional: `OmicsSomaticMutations_LoF_zyg.csv.gz`, `hd_calls_cn_below_0.3.csv.gz` and `cn_default_lines.csv` in `data/raw/`. The steps read them when they exist and otherwise compute the same inputs from the full release files. They were used to move a compact copy of the inputs to another machine (see the deviations in `scripts/benchmark/PLAN*.md`); `scripts/benchmark/S01_optional_prefilter.R` writes them.

## How to run

R 4.3 or newer. The benchmark steps were run with R 4.3.3 and glmnet 4.1.8, the four-pair analysis with R 4.6.1 (`results/final_mutation_biomarkers/session_info.txt`).

```r
install.packages(c("data.table", "glmnet", "sandwich", "lmtest", "ggplot2", "R.utils"))
```

`R.utils` is needed by `data.table::fread` to read the `.gz` files, including the paralog list.

Open `paralog-dependency-mutation-detail.Rproj` in RStudio so that the working directory is the project root. The steps depend on each other's caches, so run them in this order:

```r
source("run_benchmark.R")          # paralog benchmark -> results/paralog_benchmark/
source("run_rnai_validation.R")    # RNAi -> results/paralog_rnai/
source("run_zygosity.R")           # zygosity -> results/paralog_zygosity/
source("run_protein.R")            # protein -> results/paralog_protein/

source("run_deletions.R")          # deletion-aware benchmark -> results/paralog_benchmark_deletions/

# post hoc checks from the result tables (no DepMap files needed) -> results/paralog_checks/
source("scripts/benchmark/C01_checks_from_tables.R")

# original four-pair analysis -> results/final_mutation_biomarkers/
source("scripts/research/run_all.R")
```

Each `run_*.R` writes `session_info.txt` (R and package versions) into its results folder.

The benchmark is the slow step. From a terminal, `BENCH_CORES=4 Rscript run_benchmark.R` uses more cores. The relaxed-threshold run uses the same code with `BENCH_MIN1=5 BENCH_MIN2=5 BENCH_OUT_DIR=results/paralog_benchmark_min5`. Other paths can be changed through environment variables listed in `scripts/benchmark/*00*.R`.

Tests on synthetic data, with no DepMap files needed:

```r
source("tests/test_benchmark_synthetic.R")   # benchmark steps B01-B04 end to end
source("tests/test_zygosity_classes.R")      # zygosity classes of PLAN_zygosity.md
source("tests/test_invariants.R")            # four-pair steps 12-13: grouped folds, model list
```

The RNAi, deletion and protein steps have no tests of their own.

## Repository layout

| Folder | Contents |
|---|---|
| `run_*.R` | One runner per benchmark step, started from the project root |
| `scripts/benchmark/` | Plans (`PLAN*.md`) and code: B = benchmark, D = deletions, R = RNAi, Z = zygosity, P = protein, C = post hoc checks from result tables, S = input helpers (optional prefilter, file manifest) |
| `scripts/research/` | Original four-pair pipeline, steps 00–19 (see `results/final_mutation_biomarkers/RESULTS_SUMMARY.md` and `EXTENDED_RESULTS.md`) |
| `results/paralog_*/` | One folder per benchmark step: `*_RESULTS.md`, `tables/`, `figures/` |
| `results/paralog_checks/` | Post hoc checks (`CHECKS_RESULTS.md`, `tables/`) |
| `results/final_mutation_biomarkers/` | Results of the four-pair analysis |
| `data/external/` | Paralog pair list |
| `tests/` | Synthetic-data tests |

## Variables

- `effect`: CRISPR gene effect (Chronos) of gene B, or DEMETER2 score in RNAi. More negative means stronger dependency: about 0 is no effect, about −1 is similar to common essential genes.
- `status`: 0/1/2 from `OmicsSomaticMutationsMatrixDamaging.csv`. 0 = no damaging (LikelyLoF) variant. DepMap's rule for 2: the allele fractions of all damaging variants of the gene in the line add up to more than 0.95; otherwise 1 (26Q3 mutation pipeline documentation, see References). In the 26Q3 files a single variant with genotype `1|1` is also in status 2. DepMap sets this genotype when the allele fraction is above 0.9 (at depth ≥ 8), so single variants with allele fraction 0.90–0.95 are in status 2 as well (`results/paralog_zygosity/tables/Z01_genotype_vs_af.csv`, `Z01_status_vs_zygosity.csv`). Some lines reach status 2 only by adding up several heterozygous variants.
- `binary`: `status > 0`.
- Zygosity classes (`bi`, `possible_bi`, `mono`): see section 3 and `scripts/benchmark/PLAN_zygosity.md`. "Complete loss" in the text means the `bi` class: no intact copy is expected to remain. For an X-linked gene in a male line this is loss of the single copy, not of two copies.
- HD (homozygous deletion): relative copy number < 0.3 in `OmicsCNGeneWGS.csv`, with a gene-level expression check as in De Kegel et al. (2021).
- `expression_A`, `expression_B`: log2(TPM + 1). `lineage`: OncotreeLineage.

## Limitations

- **Few pairs.** Cross-pair statistics rest on 5 signal pairs (5 clusters); biallelic groups have 6–38 lines. The pairs differ strongly in the size of the effect, so no single pooled number describes them.
- **Narrow universe.** Gene A needs enough lines in both categories, which leaves 33 genes, mostly tumour suppressors and long, often-mutated genes.
- **Same-data selection.** Signal pairs are selected and evaluated in the same release. Questions were refined after seeing the data. Effect sizes of selected pairs are likely overestimated.
- **p-values are too small.** They use HC1 cluster-robust errors; about 10% of random controls reach nominal p < 0.05, and the problem grows when a group has few lines. No permutation test or small-sample correction has been run yet.
- **RNAi is not fully independent.** It uses the same mutation calls and mostly the same cell lines (only 63 new); only 3 of 5 signal pairs are testable; several pairs were first reported from RNAi screens.
- **Zygosity is inferred** from allele fraction and genotype. The files used here have no allele-specific copy number or per-gene LOH, so "both copies lost" is never observed directly. Phase is known for about 5% of variants, so cis and trans can rarely be separated. An allele fraction near 1 does not tell copy-neutral LOH from deletion of the other copy.
- **STAG2 is on chromosome X.** Most of its status-2 lines are male, where one mutated copy is complete loss. In female lines a heterozygous variant can sit on the active X and also be complete loss; this was not tested. It may explain why 5 of 14 status-1 lines depend on STAG1 (effect ≤ −0.5), so "monoallelic ≈ wild type" does not hold for this pair.
- **Status 0 is not always intact.** The mutation benchmark counts a line as wild type when it has no LoF variant. Lines that lost gene A by deletion or silencing are in that group and pull the contrast towards 0. The deletion benchmark covers homozygous deletions only.
- **Status and MSI.** Status-1 lines are enriched for MSI (for ARID1A 39% of status-1 lines against 2% of wild-type lines; `09_covariate_balance.csv`), so many single variants are passenger hits in hypermutated lines. For PDS5B → PDS5A most mutant lines are MSI-high and the two cannot be separated by exclusion.
- **Covariates.** Every model adjusts for expression of A, which truncating variants lower through nonsense-mediated decay; the status coefficients are therefore effects beyond the mRNA level of A. Mutations of gene B in the same line are recorded (`n_statusB_mut` in `B03_pair_results.csv`: 29 of 139 ARID1A-mutant lines, 21 of 73 EP300-mutant lines) but not modelled.
- **Prediction ladder.** Ridge regression also shrinks the mutation terms, and the intervals condition on one set of folds (3 repeats). Small gains for small groups are uncertain beyond their printed intervals.
- **LikelyLoF variants only.** A variant counts when DepMap flags it as `LikelyLoF` (OncoKB loss-of-function or VEP impact HIGH). Other damaging variants, for example dominant-negative missense variants, are treated as wild type.
- **Protein:** the pre-specified ProCan test failed; the supporting evidence comes from CCLE (three of five genes) and from an exploratory missingness test. Total protein is measured; a stable truncated fragment would count as present.
- **Deletions:** HD calls depend on one copy-number threshold, which does not fit X-linked genes in male lines. "HD" of chromosome-Y genes is sex or loss of Y, not a focal tumour deletion; the DDX3Y → DDX3X association (q = 0.08) agrees with the published loss-of-Y dependency (Köferle et al. 2022). ACOT1 and APOBEC3B are deleted in very many lines (APOBEC3B is a common germline deletion polymorphism), so their small effects are not tumour-specific loss. 44 of 58 positive associations come from the 9p21 interferon cluster and are probably co-deletion artefacts.
- All results are associations in cell lines, not causal or therapeutic claims.

## Known issues

In the original four-pair pipeline (`scripts/research/`); they do not affect the benchmark code:

- Steps 04 and 06 use folds stratified by status but not grouped by patient, and the tables at the top of `RESULTS_SUMMARY.md` come from them. Step 12 repeats the ladder with patient-grouped folds and gives similar gains (`EXTENDED_RESULTS.md`).
- Step 05 is named "cluster bootstrap" but resamples cell lines, not patients.
- Step 17 adjusts `expression_B` for `expression_A`, which is itself affected by the mutation. This inflates the apparent STAG1 increase in STAG2-mutant lines: +1.31 with the adjustment, +0.35 without it. The same adjustment is applied to the other three pairs.
- In step 16 the decoy targets are not clean controls: 38% of CREBBP-mutant lines are also ARID1A-mutant, versus 10% of other lines. The test covers the mutation × expression interaction only, not the main effect of the mutation.
- Step 09 (covariate checks) wrote its tables, but its summary step (10–11) is switched off, so these results are not described in any report.
- Multiple-testing correction is done separately inside each step.
- Lineage order, and with it some random seeds, depends on the system locale. Fix: `Sys.setlocale("LC_COLLATE", "C")` (already set in the benchmark code).

Fixed on 2026-12-25 (code and stored outputs):

- `RESULTS_SUMMARY.md` left out the binary → category rows of the bootstrap table because of a filter bug in step 08. The rows are restored from `05_cluster_bootstrap_oof_gain.csv`.
- The `comparison` column of step 13 was mislabelled; it is now built from `from` and `to`. `EXTENDED_RESULTS.md` now shows the step-13 ladder table. A re-run of step 13 from the stored predictions reproduced every number.
- `session_info.txt` of the four-pair analysis is now written at the end of `run_all.R`, not whenever the setup file is sourced, so the tests no longer overwrite it.

## References

Data and methods:

- DepMap, Broad Institute. DepMap Public 26Q3 (cite the figshare record of the release). https://depmap.org/portal
- DepMap. 26Q3 Mutation Pipeline Documentation (definition of `LikelyLoF`, of the genotype call and of the 0/1/2 damaging matrix). https://storage.googleapis.com/shared-portal-files/Tools/26Q3_Mutation_Pipeline_Documentation.pdf
- Tsherniak A et al. (2017). Defining a cancer dependency map. Cell. doi:10.1016/j.cell.2017.06.010
- Dempster JM et al. (2021). Chronos: a cell population dynamics model of CRISPR experiments that improves inference of gene fitness effects. Genome Biology. doi:10.1186/s13059-021-02540-7
- McFarland JM et al. (2018). Improved estimation of cancer dependencies from large-scale RNAi screens using model-based normalization and data integration. Nature Communications 9:4610. doi:10.1038/s41467-018-06916-5
- Gonçalves E et al. (2022). Pan-cancer proteomic map of 949 human cell lines. Cancer Cell 40:835–849. doi:10.1016/j.ccell.2022.06.010
- Nusinow DP et al. (2020). Quantitative proteomics of the Cancer Cell Line Encyclopedia. Cell 180:387–402. doi:10.1016/j.cell.2019.12.023
- Dennler O, Ryan CJ (2025). Evaluating sequence and structural similarity metrics for predicting shared paralog functions. NAR Genomics and Bioinformatics. doi:10.1093/nargab/lqaf051. Data: https://github.com/cancergenetics/paralog_seq_similarity

Paralog synthetic lethality and zygosity:

- De Kegel B, Ryan CJ (2019). Paralog buffering contributes to the variable essentiality of genes in cancer cell lines. PLoS Genetics. doi:10.1371/journal.pgen.1008466
- De Kegel B et al. (2021). Comprehensive prediction of robust synthetic lethality between paralog pairs in cancer cell lines. Cell Systems 12:1144–1159. doi:10.1016/j.cels.2021.08.006
- Takemon Y, Marra MA (2023). GRETTA: an R package for mapping in silico genetic interaction and essentiality networks. Bioinformatics. doi:10.1093/bioinformatics/btad381
- Daldal N, Ajmal HB, Adams DJ, Ryan CJ (2026). Systematic prioritisation of context-specific paralog pair vulnerabilities in cancer. Genome Medicine. doi:10.1186/s13073-026-01759-y (preprint: Kebabci et al., bioRxiv, doi:10.64898/2026.01.19.700065)
- Zucker M et al. (2025). Pan-cancer analysis of biallelic inactivation in tumor suppressor genes identifies KEAP1 zygosity as a predictive biomarker in lung cancer. Cell 188:851–867. doi:10.1016/j.cell.2024.11.010
- Viswanathan SR et al. (2018). Genome-scale analysis identifies paralog lethality as a vulnerability of chromosome 1p loss in cancer. Nature Genetics. doi:10.1038/s41588-018-0155-3 (MAGOH → MAGOHB after loss of one copy)
- Neggers JE et al. (2020). Synthetic lethal interaction between the ESCRT paralog enzymes VPS4A and VPS4B in cancers harboring loss of chromosome 18q or 16q. Cell Reports. doi:10.1016/j.celrep.2020.108493
- Köferle A et al. (2022). Interrogation of cancer gene dependencies reveals paralog interactions of autosome and sex chromosome-encoded genes. Cell Reports. doi:10.1016/j.celrep.2022.110636

Individual pairs (the signal pairs are written loss → dependency; some papers show the opposite direction of the same pair):

- Helming KC et al. (2014). ARID1B is a specific vulnerability in ARID1A-mutant cancers. Nature Medicine. doi:10.1038/nm.3480
- Kelso et al. (2017). Chromatin accessibility underlies synthetic lethality of SWI/SNF subunits in ARID1A-mutant cancers. eLife. doi:10.7554/eLife.30506
- Schick S et al. (2019). Systematic characterization of BAF mutations provides insights into intracomplex synthetic lethalities in human cancers. Nature Genetics. doi:10.1038/s41588-019-0477-9
- Hoffman GR et al. (2014). Functional epigenetics approach identifies BRM/SMARCA2 as a critical synthetic lethal target in BRG1-deficient cancers. PNAS. doi:10.1073/pnas.1316793111
- Ehrenhöfer-Wölfer K et al. (2019). SMARCA2-deficiency confers sensitivity to targeted inhibition of SMARCA4 in esophageal squamous cell carcinoma cell lines. Scientific Reports 9:11661. doi:10.1038/s41598-019-48152-x (opposite direction: SMARCA2 loss → SMARCA4)
- van der Lelij P et al. (2017). Synthetic lethality between the cohesin subunits STAG1 and STAG2 in diverse cancer contexts. eLife. doi:10.7554/eLife.26980
- Benedetti L et al. (2017). Synthetic lethal interaction between the tumour suppressor STAG2 and its paralog STAG1. Oncotarget. doi:10.18632/oncotarget.16838
- Ogiwara H et al. (2016). Targeting p300 addiction in CBP-deficient cancers causes synthetic lethality by apoptotic cell death due to abrogation of MYC expression. Cancer Discovery. doi:10.1158/2159-8290.CD-15-0754 (CREBBP loss → EP300, the pair that misses at q = 0.07; no single-pair paper is cited here for EP300 → CREBBP or PDS5B → PDS5A, which carry the synthetic-lethal label from combinatorial screens)

## License

DepMap data are generally released under CC BY 4.0. No license has been chosen for the code yet.

Anna Mikhailova, University of Toronto
