# RNAi validation settings (plan: scripts/benchmark/PLAN_rnai.md); needs B00_setup.R first
rcfg <- list(
  out_dir = Sys.getenv("BENCH_RNAI_OUT_DIR", "results/paralog_rnai"),
  rnai_file = Sys.getenv("BENCH_RNAI_FILE", file.path(bcfg$raw_dir, "RNAi_D2_gene_effect.csv")),
  rnai_source = "DEMETER2 combined RNAi (Achilles + DRIVE + Marcotte), figshare 10.6084/m9.figshare.9170975",
  bench_table_dir = Sys.getenv("BENCH_MAIN_TABLES", "results/paralog_benchmark/tables"),
  min_mut = 5L,        # status > 0 lines needed to analyse a pair
  min_cv = 5L,         # status-1 and status-2 lines needed for the ladder
  min_indep_mut = 3L,  # mutant lines without CRISPR data needed for the independent-subset estimate
  hd_cn = 0.3, min_hd_lines = 3L,
  seed = 20261203L,
  secondary = data.table(A = c("RBM10", "ARAF"), B = c("RBM5", "RAF1"), kind = c("mut", "del"),
                         source = c("min5 candidate", "deletion candidate"))
)
rcfg$table_dir <- file.path(rcfg$out_dir, "tables")
rcfg$figure_dir <- file.path(rcfg$out_dir, "figures")
rcfg$cache_dir <- file.path(rcfg$out_dir, "cache")
for (p in c(rcfg$table_dir, rcfg$figure_dir, rcfg$cache_dir)) dir.create(p, recursive = TRUE, showWarnings = FALSE)
rsave <- function(x, name) fwrite(as.data.table(x), file.path(rcfg$table_dir, name))
rladder <- ladder_formulas[c("K", "A", "B", "E")]
rsteps <- data.table(gain = c("G_signal", "G_category", "G_paralog_expr"),
                     from = c("K", "A", "B"), to = c("A", "B", "E"))
