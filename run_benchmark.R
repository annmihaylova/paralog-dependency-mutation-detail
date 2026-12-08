# paralog benchmark: run from the project root
# Rscript run_benchmark.R          full run (resumes from cached pairs)
# BENCH_CORES=4 Rscript run_benchmark.R
source("scripts/benchmark/B00_setup.R")
if (!file.exists(file.path(bcfg$cache_dir, "inputs.rds"))) source("scripts/benchmark/B01_data_and_pairs.R")
source("scripts/benchmark/B02_association_and_cv.R")
source("scripts/benchmark/B03_meta_analysis.R")
if (requireNamespace("ggplot2", quietly = TRUE)) source("scripts/benchmark/B04_figures.R")
writeLines(c(paste("DepMap release:", bcfg$release), capture.output(sessionInfo())),
           file.path(bcfg$out_dir, "session_info.txt"))
