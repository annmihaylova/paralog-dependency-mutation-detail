# Paralog dependency in DepMap follows biallelic loss of gene A

Analysis of DepMap Public 26Q3 data in R.

Some cancer cell lines lose gene A and then depend on its paralog, gene B (for example ARID1A → ARID1B). These dependencies are usually predicted from a binary "gene A is mutated" call. This project asks what in the mutation of gene A actually carries the dependency, and how much more than the binary call is worth knowing.

Main result: in every pair where a mutation-linked paralog dependency is found, the dependency sits in lines with **biallelic** loss of gene A. Lines with a single heterozygous loss-of-function variant are close to wild type. DepMap's damaging-mutation category 2 is a good practical proxy for this biallelic loss, and these lines have lost most or all of the protein of gene A. Variant-level detail beyond that (allele fraction, counts of LoF variants, copy number of A) adds no consistent information.

None of the paralog pairs is new. The contribution is the zygosity analysis: earlier systematic studies either did not separate mono- from biallelic loss in cell-line dependencies, or studied zygosity in patient tumours without dependency data (see [References](#references)). This is exploratory secondary-data analysis; all results are associations.

![Dependency on the paralog by zygosity of gene-A loss, in CRISPR and RNAi screens](results/paralog_zygosity/figures/Z_Figure_1_zygosity_effects.png)

*Difference in the effect of losing gene B versus wild-type lines, by zygosity of the gene-A loss. More negative means stronger dependency; numbers are cell lines.*

## Main results

Numbers are copied from the result files in `results/`; each section names its file.

### 1. Mutation-linked paralog dependencies are rare and are known pairs

`results/paralog_benchmark/BENCHMARK_RESULTS.md`

- Universe: Ensembl 111 paralog pairs (sequence identity ≥ 0.20, both directions). Gene A needs ≥ 10 lines with DepMap status 1 and ≥ 10 with status 2: 33 genes A, 130 analysed paralog pairs, 157 matched random gene pairs as controls.
- Signal pairs (β of binary mutation < 0, BH q < 0.05): **ARID1A → ARID1B, STAG2 → STAG1, EP300 → CREBBP, PDS5B → PDS5A, SMARCA4 → SMARCA2**. All five are known synthetic-lethal pairs. Controls: 0 of 157. CREBBP → EP300 just misses (q = 0.07).
- With relaxed thresholds (≥ 5 / ≥ 5 lines; 414 pairs) the picture is the same, plus one weak candidate, RBM10 → RBM5.
- Adding homozygous deletions as a second route to loss of A (`results/paralog_benchmark_deletions/`) gives 10 signal pairs. The extra ones are small-effect pairs driven by very common deletions, plus one sizeable candidate, ARAF → RAF1, which is **not** supported by RNAi.

### 2. The dependency sits in category 2, not in "any mutation"

Same file, prediction ladder on mutant lines with patient-grouped nested cross-validation. Gains are reductions in out-of-fold RMSE; medians over the 5 signal pairs with 95% cluster-bootstrap intervals over genes A.

| Information added | Median gain | 95% CI |
|---|---|---|
| DepMap category 0/1/2 instead of binary call | 0.065 | [0.022, 0.189] |
| Copy number of A | 0.000 | [−0.002, 0.001] |
| Allele fraction + LoF variant counts | 0.000 | [−0.016, 0.022] |
| Expression of gene B | 0.013 | [0.003, 0.026] |

In non-signal paralog pairs and in controls all gains are ≈ 0. The best models explain 18–54% of the variance in dependency among mutant lines.

### 3. Biallelic, not monoallelic, loss of A carries the dependency

`results/paralog_zygosity/ZYGOSITY_RESULTS.md`

Zygosity classes from LikelyLoF variants: **bi** = allele fraction ≥ 0.9 or variants in trans; **mono** = heterozygous, subclonal or cis; **possible bi** = ≥ 2 variants with unknown phase. Difference in gene effect of B versus wild-type lines (CRISPR, adjusted for expression of A and lineage):

| Pair | mono (n) | possible bi (n) | bi (n) | one-sided p, bi < mono |
|---|---|---|---|---|
| ARID1A → ARID1B | −0.10 (63) | −0.30 (38) | −0.46 (38) | 3e−6 |
| EP300 → CREBBP | −0.04 (53) | −0.82 (9) | −1.18 (11) | 7e−14 |
| PDS5B → PDS5A | −0.14 (24) | −0.79 (11) | −1.25 (6) | 4e−5 |
| SMARCA4 → SMARCA2 | +0.04 (20) | −0.01 (4) | −0.37 (38) | 4e−4 |
| STAG2 → STAG1 | −0.26 (14) | — (0) | −0.86 (15) | 4e−4 |

- Pooled bi − mono: **−0.53 [−0.63, −0.42]**. With MSIScore as a covariate −0.53; without MSI-high lines −0.46 [−0.59, −0.32].
- DepMap status 2 is mostly homozygous variants (1463 lines) plus ~13% lines with several unphased heterozygous variants. Zygosity classes do not predict better than status (median gain 0.005 [−0.009, 0.010]), so status 2 is already a good proxy for biallelic loss.
- Homozygous truncating variants go with much lower mRNA of A (mean z −1.38), as expected from nonsense-mediated decay; heterozygous ones do not (−0.03).

### 4. The pattern replicates in RNAi screens

`results/paralog_rnai/RNAI_RESULTS.md` — DEMETER2 combined RNAi (Achilles + DRIVE + Marcotte), with the same 26Q3 predictors.

- 3 of the 5 signal pairs are testable (PDS5A is not in the RNAi data; STAG1 has only 4 STAG2-mutant lines). All 3 replicate the binary association (one-sided Holm p ≤ 0.007); controls 10 of 129 at p < 0.05 (7.8%).
- β(status 2) < β(status 1) in all 3; in RNAi, status-1 lines are close to wild type.
- Bi − mono pooled: −0.33 [−0.43, −0.22], p < 0.05 in all 3 pairs.

### 5. Status-2 lines have lost the protein of A

`results/paralog_protein/PROTEIN_RESULTS.md`

- CCLE proteomics (TMT): status 2 vs status 1 pooled −2.05 SD [−2.50, −1.60]; bi − mono −3.45 SD [−3.88, −3.01].
- ProCan (DIA-MS): the pre-specified primary test **did not pass** (only 2 genes analysable, pooled −1.01 [−2.30, 0.29]). In DIA a lost protein is simply not detected: it is missing in 54–100% of status-2 lines versus ≤ 4% of wild-type lines (exploratory test added after the run).
- Adding protein level to the dependency model does not change the status-2 effect: status 2 already carries that information.

## How the question developed

The project started as a four-pair analysis (ARID1A → ARID1B, SMARCA4 → SMARCA2, STAG2 → STAG1, CREBBP → EP300) asking whether detailed mutation annotation improves prediction over a binary call (`scripts/research/`, `results/final_mutation_biomarkers/`). It found that category 0/1/2 plus expression of gene B carried almost all the information. The benchmark then extended this to all testable paralog pairs with random controls, and the follow-ups (deletions, RNAi, zygosity, protein) asked why category 2 works.

Each benchmark step has a written analysis plan fixed **before** the corresponding run (`scripts/benchmark/PLAN*.md`), with deviations logged in the plan. The questions themselves were refined after looking at the same DepMap release.

## Data

Raw data are not in the repository. Put files in `data/raw/`. Don't mix DepMap releases.

**DepMap Public 26Q3** ([DepMap portal](https://depmap.org/portal/data_page/)):

- `Model.csv`, `CRISPRGeneEffect.csv`, `OmicsSomaticMutationsMatrixDamaging.csv`, `OmicsSomaticMutations.csv`, `OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv`, `OmicsCNGeneWGS.csv`
- `OmicsGlobalSignatures.csv` (MSI score; zygosity step and covariate checks)
- `CRISPRConfounders.csv` (optional, four-pair covariate checks)

**Other sources:**

- Paralog pairs: `data/external/ens111_paralog_pairs.csv.gz` (included), from Ensembl 111 as prepared by Dennler & Ryan (2025), https://github.com/cancergenetics/paralog_seq_similarity
- RNAi: DEMETER2 combined `gene_effect.csv`, figshare 9170975, saved as `data/raw/RNAi_D2_gene_effect.csv` (md5 95a61941dcfb606d382a4fbd8caaf895)
- ProCan proteomics: `data/raw/Proteomics_20250211.zip` from Cell Model Passports
- CCLE proteomics: `data/raw/protein_quant_current_normalized.csv.gz` (Gygi lab)

Only rows with `IsDefaultEntryForModel == "Yes"` are used; tables are joined by `ModelID`.

## How to run

R 4.3 or newer:

```r
install.packages(c("data.table", "glmnet", "sandwich", "lmtest", "ggplot2", "R.utils"))
```

Open `ARID1B-dependency.Rproj` in RStudio so that the working directory is the project root. The steps depend on each other's caches, so run them in this order:

```r
source("run_benchmark.R")          # paralog benchmark -> results/paralog_benchmark/
source("run_rnai_validation.R")    # RNAi -> results/paralog_rnai/
source("run_zygosity.R")           # zygosity -> results/paralog_zygosity/
source("run_protein.R")            # protein -> results/paralog_protein/
source("run_deletions.R")          # homozygous deletions -> results/paralog_benchmark_deletions/

# original four-pair analysis -> results/final_mutation_biomarkers/
source("scripts/research/run_all.R")
```

The benchmark is the slow step. From a terminal, `BENCH_CORES=4 Rscript run_benchmark.R` uses more cores. The relaxed-threshold run uses the same code with `BENCH_MIN1=5 BENCH_MIN2=5 BENCH_OUT_DIR=results/paralog_benchmark_min5`. Other paths can be changed through environment variables listed in `scripts/benchmark/*00*.R`.

Tests on synthetic data, with no DepMap files needed:

```r
source("tests/test_benchmark_synthetic.R")
source("tests/test_invariants.R")
```

## Repository layout

| Folder | Contents |
|---|---|
| `run_*.R` | One runner per benchmark step, started from the project root |
| `scripts/benchmark/` | Plans (`PLAN*.md`) and code: B = benchmark, D = deletions, R = RNAi, Z = zygosity, P = protein |
| `scripts/research/` | Original four-pair pipeline, steps 00–19 (see `results/final_mutation_biomarkers/RESULTS_SUMMARY.md` and `EXTENDED_RESULTS.md`) |
| `results/paralog_*/` | One folder per benchmark step: `*_RESULTS.md`, `tables/`, `figures/` |
| `results/final_mutation_biomarkers/` | Results of the four-pair analysis |
| `data/external/` | Paralog pair list |
| `tests/` | Synthetic-data tests |

## Variables

- `effect`: CRISPR gene effect (Chronos) of gene B, or DEMETER2 score in RNAi. More negative means stronger dependency: about 0 is no effect, about −1 is similar to common essential genes.
- `status`: 0/1/2 from `OmicsSomaticMutationsMatrixDamaging.csv`. 0 = no damaging (LikelyLoF) variant. In practice single variants with allele fraction ≥ ~0.9 are in status 2, and some lines reach status 2 by adding up several heterozygous variants.
- `binary`: `status > 0`.
- Zygosity classes (`bi`, `possible_bi`, `mono`): see section 3 and `scripts/benchmark/PLAN_zygosity.md`.
- HD (homozygous deletion): relative copy number < 0.3 in `OmicsCNGeneWGS.csv`, with a gene-level expression check as in De Kegel et al. (2021).
- `expression_A`, `expression_B`: log2(TPM + 1). `lineage`: OncotreeLineage.

## Limitations

- **Few pairs.** Cross-pair statistics rest on 5 signal pairs (5 clusters); biallelic groups have 6–38 lines.
- **Same-data selection.** Signal pairs are selected and evaluated in the same release. Questions were refined after seeing the data.
- **RNAi is not fully independent.** It uses the same mutation calls and mostly the same cell lines (only 63 new); only 3 of 5 signal pairs are testable; several pairs were first reported from RNAi screens.
- **Zygosity is inferred** from allele fraction. Phase is known for about 5% of variants, so cis and trans can rarely be separated. STAG2 is on chromosome X, so "biallelic" there mixes LOH and hemizygosity.
- **Protein:** the pre-specified ProCan test failed; the supporting evidence comes from CCLE and from an exploratory missingness test.
- **Pooled estimates** treat pairs as independent although they share cell lines.
- **Deletions:** HD calls depend on one copy-number threshold; very frequent "HD" (chromosome Y, ACOT1, APOBEC3B) is not tumour loss; 44 of 58 positive associations come from the 9p21 interferon cluster and are probably co-deletion artefacts.
- All results are associations in cell lines, not causal or therapeutic claims.

## Known issues

In the original four-pair pipeline (`scripts/research/`):

- Step 17 adjusts `expression_B` for `expression_A`, which is itself affected by the mutation. This inflates the apparent STAG1 increase in STAG2-mutant lines: +1.31 with the adjustment, +0.35 without it.
- In step 16 the decoy targets are not clean controls: 38% of CREBBP-mutant lines are also ARID1A-mutant, versus 10% of other lines.
- Lineage order, and with it some random seeds, depends on the system locale. Fix: `Sys.setlocale("LC_COLLATE", "C")` (already set in the benchmark code).

## References

Data and methods:

- DepMap, Broad Institute. DepMap Public 26Q3 (cite the figshare record of the release). https://depmap.org/portal
- Tsherniak A et al. (2017). Defining a cancer dependency map. Cell.
- Dempster JM et al. (2021). Chronos: a cell population dynamics model of CRISPR experiments that improves inference of gene fitness effects. Genome Biology. doi:10.1186/s13059-021-02540-7
- McFarland JM et al. (2018). Improved estimation of cancer dependencies from large-scale RNAi screens using model-based normalization and data integration. Nature Communications 9:4610. doi:10.1038/s41467-018-06916-5
- Gonçalves E et al. (2022). Pan-cancer proteomic map of 949 human cell lines. Cancer Cell 40:835–849. doi:10.1016/j.ccell.2022.06.010
- Nusinow DP et al. (2020). Quantitative proteomics of the Cancer Cell Line Encyclopedia. Cell 180:387–402. doi:10.1016/j.cell.2019.12.023
- Dennler & Ryan (2025). Paralog sequence-similarity data. https://github.com/cancergenetics/paralog_seq_similarity

Paralog synthetic lethality and zygosity:

- De Kegel B, Ryan CJ (2019). Paralog buffering contributes to the variable essentiality of genes in cancer cell lines. PLoS Genetics. doi:10.1371/journal.pgen.1008466
- De Kegel B et al. (2021). Comprehensive prediction of robust synthetic lethality between paralog pairs in cancer cell lines. Cell Systems 12:1144–1159. doi:10.1016/j.cels.2021.08.006
- Kebabci et al. (2026). A predicted cancer dependency map for paralog pairs. bioRxiv. doi:10.64898/2026.01.19.700065
- Zucker M et al. (2025). Pan-cancer analysis of biallelic inactivation in tumor suppressor genes identifies KEAP1 zygosity as a predictive biomarker in lung cancer. Cell 188:851–867. doi:10.1016/j.cell.2024.11.010

Individual pairs:

- Helming KC et al. (2014). ARID1B is a specific vulnerability in ARID1A-mutant cancers. Nature Medicine. doi:10.1038/nm.3480
- Kelso et al. (2017). Chromatin accessibility underlies synthetic lethality of SWI/SNF subunits in ARID1A-mutant cancers. eLife. doi:10.7554/eLife.30506
- Schick S et al. (2019). Systematic characterization of BAF mutations provides insights into intracomplex synthetic lethalities in human cancers. Nature Genetics. doi:10.1038/s41588-019-0477-9
- Hoffman GR et al. (2014). Functional epigenetics approach identifies BRM/SMARCA2 as a critical synthetic lethal target in BRG1-deficient cancers. PNAS. doi:10.1073/pnas.1316793111
- Ehrenhöfer-Wölfer K et al. (2019). SMARCA2-deficiency confers sensitivity to targeted inhibition of SMARCA4 in esophageal squamous cell carcinoma cell lines. Scientific Reports 9:11661.
- van der Lelij P et al. (2017). Synthetic lethality between the cohesin subunits STAG1 and STAG2 in diverse cancer contexts. eLife. doi:10.7554/eLife.26980
- Benedetti L et al. (2017). Synthetic lethal interaction between the tumour suppressor STAG2 and its paralog STAG1. Oncotarget. doi:10.18632/oncotarget.16838
- Ogiwara H et al. (2016). Targeting p300 addiction in CBP-deficient cancers causes synthetic lethality by apoptotic cell death due to abrogation of MYC expression. Cancer Discovery. doi:10.1158/2159-8290.CD-15-0754

## License

DepMap data are generally released under CC BY 4.0. No license has been chosen for the code yet.

Anna Mikhailova, University of Toronto
