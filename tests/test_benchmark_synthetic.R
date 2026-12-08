# end-to-end test of the benchmark on synthetic DepMap-like files
# Rscript tests/test_benchmark_synthetic.R   (from the project root)
suppressPackageStartupMessages(library(data.table))
set.seed(1)
tmp <- tempfile("bench_"); raw <- file.path(tmp, "raw"); dir.create(raw, recursive = TRUE)
n <- 400
ids <- sprintf("ACH-%06d", seq_len(n))
genes <- data.table(sym = c("ARID1A", "ARID1B", "STAG2", "STAG1", paste0("G", 1:30)),
                    ent = c(8289, 57492, 10735, 10274, 900001:900030))
col <- function(i) sprintf("%s (%d)", genes$sym[i], genes$ent[i])
lin <- sample(c("Lung", "Bowel", "Skin", "Breast", "CNS/Brain"), n, TRUE)
fwrite(data.table(ModelID = ids, PatientID = sprintf("P%05d", c(1:380, sample(1:380, 20))),
                  OncotreeLineage = lin), file.path(raw, "Model.csv"))
st <- matrix(sample(0:2, n * nrow(genes), TRUE, prob = c(0.85, 0.08, 0.07)), n)
dam <- data.table(ModelID = ids, IsDefaultEntryForModel = "Yes", st); setnames(dam, 3:ncol(dam), col(seq_len(nrow(genes))))
fwrite(dam, file.path(raw, "OmicsSomaticMutationsMatrixDamaging.csv"))
ex <- matrix(rnorm(n * nrow(genes), 4, 1), n)
e <- matrix(rnorm(n * nrow(genes), 0, 0.2), n)
e[, 2] <- e[, 2] - 0.4 * (st[, 1] == 2) - 0.1 * (st[, 1] == 1) - 0.05 * ex[, 2]
e[, 4] <- e[, 4] - 0.8 * (st[, 3] == 2) - 0.2 * (st[, 3] == 1)
w <- function(m, f, default = TRUE) {
  d <- data.table(ModelID = ids, m); setnames(d, 2:ncol(d), col(seq_len(nrow(genes))))
  if (default) d[, IsDefaultEntryForModel := "Yes"]
  fwrite(d, file.path(raw, f))
}
w(e, "CRISPRGeneEffect.csv", FALSE)
w(ex, "OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv")
w(matrix(rnorm(n * nrow(genes), 1, 0.1), n), "OmicsCNGeneWGS.csv")
v <- rbindlist(lapply(seq_len(nrow(genes)), function(j) {
  m <- which(st[, j] > 0)
  if (!length(m)) return(NULL)
  data.table(ModelID = ids[m], HugoSymbol = genes$sym[j], EntrezGeneID = genes$ent[j],
             AF = ifelse(st[m, j] == 2, runif(length(m), 0.96, 1), runif(length(m), 0.1, 0.6)),
             VariantInfo = sample(c("frameshift_variant", "stop_gained", "splice_donor_variant"), length(m), TRUE),
             LikelyLoF = TRUE, IsDefaultEntryForModel = "Yes")
}))
fwrite(v, file.path(raw, "OmicsSomaticMutations.csv"))

Sys.setenv(BENCH_RAW_DIR = raw, BENCH_OUT_DIR = file.path(tmp, "out"), BENCH_CORES = "1")
source("scripts/benchmark/B00_setup.R")
bcfg$cv_repeats <- 1L; bcfg$pair_boot <- 50L; bcfg$meta_boot <- 50L; bcfg$n_controls_per_A <- 2L
source("scripts/benchmark/B01_data_and_pairs.R")
stopifnot(all(c("8289", "10735") %in% inputs$pairs[type == "paralog", A_entrez]))
source("scripts/benchmark/B02_association_and_cv.R")
source("scripts/benchmark/B03_meta_analysis.R")
x <- tab[A == "ARID1A" & B == "ARID1B"]
stopifnot(nrow(x) == 1L, x$est_status_factor2 < -0.25, x$G_signal > 0)
y <- tab[A == "STAG2" & B == "STAG1"]
stopifnot(nrow(y) == 1L, y$est_status_factor2 < -0.6)
stopifnot(nrow(tab[type == "control"]) > 0L)
cat("Synthetic benchmark test passed:", nrow(tab), "pairs\n")
source("scripts/benchmark/B04_figures.R")
stopifnot(length(list.files(bcfg$figure_dir, pattern = "png$")) == 3L)
cat("Figures OK\n")
