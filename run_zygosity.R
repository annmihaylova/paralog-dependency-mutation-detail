# zygosity of gene-A loss (plan: scripts/benchmark/PLAN_zygosity.md)
# needs the CRISPR benchmark cache (run_benchmark.R) and, for the RNAi part, run_rnai_validation.R
# Rscript run_zygosity.R
source("scripts/benchmark/B00_setup.R")
source("scripts/benchmark/Z00_config.R")
inputs <- readRDS(file.path(bcfg$cache_dir, "inputs.rds"))
if (!file.exists(file.path(zcfg$cache_dir, "zinputs.rds"))) source("scripts/benchmark/Z01_zygosity_inputs.R")
source("scripts/benchmark/Z02_zygosity_pairs.R")
source("scripts/benchmark/Z03_zygosity_meta.R")
if (requireNamespace("ggplot2", quietly = TRUE)) source("scripts/benchmark/Z04_zygosity_figures.R")
writeLines(c(paste("DepMap release:", bcfg$release), capture.output(sessionInfo())),
           file.path(zcfg$out_dir, "session_info.txt"))
