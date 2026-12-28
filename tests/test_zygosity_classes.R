# unit test of the zygosity classes of PLAN_zygosity.md (no DepMap files needed)
# Rscript tests/test_zygosity_classes.R   (from the project root)
suppressPackageStartupMessages(library(data.table))
Sys.setenv(BENCH_ZYG_OUT_DIR = tempfile("zyg_"))
source("scripts/benchmark/Z00_config.R")

cases <- list(
  list("hom",            af = 0.97,          gt = "1|1",             ps = NA),
  list("hom",            af = 0.92,          gt = "0/1",             ps = NA),            # AF >= 0.90 without the 1|1 genotype
  list("het",            af = 0.50,          gt = "0/1",             ps = NA),
  list("het",            af = 0.89,          gt = "0|1",             ps = "100"),
  list("subclonal",      af = 0.20,          gt = "0/1",             ps = NA),
  list("trans",          af = c(0.45, 0.50), gt = c("0|1", "1|0"),   ps = c("100", "100")),
  list("multi_cis",      af = c(0.45, 0.50), gt = c("0|1", "0|1"),   ps = c("100", "100")),
  list("multi_unphased", af = c(0.45, 0.50), gt = c("0/1", "0/1"),   ps = c(NA, NA)),
  list("multi_unphased", af = c(0.45, 0.50), gt = c("0|1", "1|0"),   ps = c("100", "200")), # different phase sets
  list("multi_unphased", af = c(0.45, 0.50), gt = c("0|1", "0/1"),   ps = c("100", NA)),    # one variant unphased
  list("multi_unphased", af = c(0.20, 0.25), gt = c("0/1", "0/1"),   ps = c(NA, NA)),       # several variants come before subclonal
  list("hom",            af = c(0.95, 0.30), gt = c("1|1", "0/1"),   ps = c(NA, NA)),       # hom wins over everything
  list("trans",          af = c(0.4, 0.4, 0.3), gt = c("0|1", "0/1", "1|0"), ps = c("7", NA, "7"))
)
for (k in seq_along(cases)) {
  x <- cases[[k]]
  got <- classify_zygosity(x$af, x$gt, as.character(x$ps))
  if (!identical(got, x[[1]])) stop(sprintf("case %d: expected %s, got %s", k, x[[1]], got))
}

# grouping into bi / possible_bi / mono and joining to a feature table
v <- data.table(ModelID = c("L1", "L2", "L2", "L3"), A_entrez = "1",
                AF = c(0.95, 0.4, 0.5, 0.2), GT = c("1|1", "0/1", "0/1", "0/1"), PS = NA_character_)
zyg <- v[, .(zclass = classify_zygosity(AF, GT, PS)), by = .(ModelID, A_entrez)]
zyg[, zyg := fcase(zclass %in% c("hom", "trans"), "bi", zclass == "multi_unphased", "possible_bi", default = "mono")]
stopifnot(identical(zyg$zyg, c("bi", "possible_bi", "mono")))
feat <- data.table(ModelID = c("L0", "L1", "L2", "L3", "L4"), A_entrez = "1", status = c(0, 2, 2, 1, 1))
out <- add_zyg(feat, zyg)
stopifnot(nrow(out) == 4L, !"L4" %in% out$ModelID,          # mutant line without a LikelyLoF record is dropped
          out[ModelID == "L0", zyg] == "wt", out[ModelID == "L1", zyg] == "bi")
unlink(zcfg$out_dir, recursive = TRUE)
cat("Zygosity class test passed:", length(cases), "cases\n")
