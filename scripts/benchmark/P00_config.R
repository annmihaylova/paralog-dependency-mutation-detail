# protein of gene A: settings (plan: scripts/benchmark/PLAN_protein.md); needs B00_setup.R
pcfg <- list(out_dir = Sys.getenv("BENCH_PROT_OUT_DIR", "results/paralog_protein"),
             procan_file = Sys.getenv("BENCH_PROCAN_FILE", file.path(bcfg$raw_dir, "Proteomics_20250211.zip")),
             ccle_file = Sys.getenv("BENCH_CCLE_PROT_FILE", file.path(bcfg$raw_dir, "protein_quant_current_normalized.csv.gz")),
             primary = "ProCan", min_n = 5L, seed = 20261205L)
pcfg$table_dir <- file.path(pcfg$out_dir, "tables"); pcfg$figure_dir <- file.path(pcfg$out_dir, "figures")
pcfg$cache_dir <- file.path(pcfg$out_dir, "cache")
for (p in c(pcfg$table_dir, pcfg$figure_dir, pcfg$cache_dir)) dir.create(p, recursive = TRUE, showWarnings = FALSE)
psave <- function(x, name) fwrite(as.data.table(x), file.path(pcfg$table_dir, name))
