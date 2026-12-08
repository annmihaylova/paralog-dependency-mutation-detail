# zygosity analysis settings and helpers (plan: scripts/benchmark/PLAN_zygosity.md); needs B00_setup.R
zcfg <- list(out_dir = Sys.getenv("BENCH_ZYG_OUT_DIR", "results/paralog_zygosity"),
             rnai_inputs = Sys.getenv("BENCH_RNAI_INPUTS", "results/paralog_rnai/cache/inputs.rds"),
             hom_af = 0.90, subclonal_af = 0.30, msi_high = 20, min_level = 3L, boot = 500L,
             seed = 20261204L)
zcfg$table_dir <- file.path(zcfg$out_dir, "tables"); zcfg$figure_dir <- file.path(zcfg$out_dir, "figures")
zcfg$cache_dir <- file.path(zcfg$out_dir, "cache")
for (p in c(zcfg$table_dir, zcfg$figure_dir, zcfg$cache_dir)) dir.create(p, recursive = TRUE, showWarnings = FALSE)
zsave <- function(x, name) fwrite(as.data.table(x), file.path(zcfg$table_dir, name))

# attach zygosity classes to a gene-A feature table (status 0 = wt; unclassifiable mutants dropped)
add_zyg <- function(a_feat, zyg) {
  x <- merge(a_feat, zyg, by = c("ModelID", "A_entrez"), all.x = TRUE)
  x[status == 0, `:=`(zclass = "wt", zyg = "wt")]
  x <- x[!is.na(zyg)]   # mutant lines without a LikelyLoF record cannot be classified
  x
}
