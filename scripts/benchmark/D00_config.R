# deletion-aware benchmark settings (plan: scripts/benchmark/PLAN_deletions.md)
dcfg <- list(out_dir = Sys.getenv("BENCH_DEL_OUT_DIR", "results/paralog_benchmark_deletions"),
             hd_cn = 0.3, min_hd_lines = 3L, min_complete = 10L, seed = 20261202L)
dcfg$table_dir <- file.path(dcfg$out_dir, "tables"); dcfg$figure_dir <- file.path(dcfg$out_dir, "figures")
dcfg$cache_dir <- file.path(dcfg$out_dir, "cache")
for (p in c(dcfg$table_dir, dcfg$figure_dir, dcfg$cache_dir)) dir.create(p, recursive = TRUE, showWarnings = FALSE)
dsave <- function(x, name) fwrite(as.data.table(x), file.path(dcfg$table_dir, name))
