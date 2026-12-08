# protein of gene A (plan: scripts/benchmark/PLAN_protein.md)
# needs the CRISPR benchmark cache (run_benchmark.R), the zygosity cache (run_zygosity.R) and, in data/raw,
# Proteomics_20250211.zip (Cell Model Passports) and protein_quant_current_normalized.csv.gz (Gygi lab)
source("scripts/benchmark/B00_setup.R")
source("scripts/benchmark/Z00_config.R")
source("scripts/benchmark/P00_config.R")
inputs <- readRDS(file.path(bcfg$cache_dir, "inputs.rds"))
zinputs <- readRDS(file.path(zcfg$cache_dir, "zinputs.rds"))
source("scripts/benchmark/P01_protein_inputs.R")
source("scripts/benchmark/P02_protein_analysis.R")
if (requireNamespace("ggplot2", quietly = TRUE)) source("scripts/benchmark/P03_protein_figures.R")
writeLines(c(paste("DepMap release:", bcfg$release), capture.output(sessionInfo())),
           file.path(pcfg$out_dir, "session_info.txt"))
