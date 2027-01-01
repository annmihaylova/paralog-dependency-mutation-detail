# deletion-aware paralog benchmark (plan: scripts/benchmark/PLAN_deletions.md)
# needs the DepMap files of the benchmark in data/raw
# Rscript run_deletions.R            (BENCH_CORES=4 for more cores)
source("scripts/benchmark/B00_setup.R")
source("scripts/benchmark/D00_config.R")
if (!file.exists(file.path(dcfg$cache_dir, "inputs.rds"))) source("scripts/benchmark/D01_deletion_inputs.R")
source("scripts/benchmark/D02_deletion_pairs.R")
source("scripts/benchmark/D03_deletion_meta.R")
if (requireNamespace("ggplot2", quietly = TRUE)) source("scripts/benchmark/D04_deletion_figures.R")
writeLines(c(paste("DepMap release:", bcfg$release), capture.output(sessionInfo())),
           file.path(dcfg$out_dir, "session_info.txt"))
