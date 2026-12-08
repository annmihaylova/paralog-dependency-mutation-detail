# RNAi validation of the paralog benchmark (plan: scripts/benchmark/PLAN_rnai.md)
# needs results/paralog_benchmark/tables/B03_pair_results.csv and data/raw/RNAi_D2_gene_effect.csv
# Rscript run_rnai_validation.R            (BENCH_CORES=4 for more cores)
source("scripts/benchmark/B00_setup.R")
source("scripts/benchmark/R00_config.R")
if (!file.exists(file.path(rcfg$cache_dir, "inputs.rds"))) source("scripts/benchmark/R01_rnai_inputs.R")
source("scripts/benchmark/R02_rnai_pairs.R")
source("scripts/benchmark/R03_rnai_meta.R")
if (requireNamespace("ggplot2", quietly = TRUE)) source("scripts/benchmark/R04_rnai_figures.R")
writeLines(c(paste("DepMap release:", bcfg$release), paste("RNAi:", rcfg$rnai_source),
             capture.output(sessionInfo())), file.path(rcfg$out_dir, "session_info.txt"))
