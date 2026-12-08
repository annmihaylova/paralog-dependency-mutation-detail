# zygosity of gene-A loss: classes per line and gene, MSI score, agreement with DepMap status
if (!exists("zcfg")) source("scripts/benchmark/Z00_config.R")
if (!exists("inputs")) inputs <- readRDS(file.path(bcfg$cache_dir, "inputs.rds"))
genes_A <- unique(inputs$pairs$A_entrez)

# LikelyLoF variants with genotype and phase: small pre-filtered file if present, else the full release file
first_existing <- function(paths) { p <- paths[file.exists(paths)]; if (length(p)) p[1] else NA_character_ }
zfile <- first_existing(c(file.path(bcfg$raw_dir, "OmicsSomaticMutations_LoF_zyg.csv.gz"),
                          "data/processed/benchmark_staging/OmicsSomaticMutations_LoF_zyg.csv.gz"))
if (is.na(zfile)) zfile <- braw("OmicsSomaticMutations.csv")
v <- fread(zfile, select = c("ModelID", "IsDefaultEntryForModel", "AF", "GT", "PS", "LikelyLoF", "EntrezGeneID"),
           colClasses = list(character = c("GT", "PS")), showProgress = FALSE)
v <- v[tolower(as.character(LikelyLoF)) %in% c("true", "t", "yes", "1") & tolower(trimws(IsDefaultEntryForModel)) == "yes"]
v[, `:=`(A_entrez = as.character(EntrezGeneID), AF = as.numeric(AF), PS = fifelse(PS %in% c("", "NA"), NA_character_, PS))]
v <- v[A_entrez %in% genes_A]
gt_audit <- v[, .(n = .N, min_af = min(AF), max_af = max(AF)), by = GT]
zsave(gt_audit, "Z01_genotype_vs_af.csv")

classify <- function(af, gt, ps) {
  hom <- gt %in% c("1|1", "1/1") | af >= zcfg$hom_af
  if (any(hom)) return("hom")
  phased <- gt %in% c("0|1", "1|0") & !is.na(ps)
  if (length(af) >= 2L) {
    for (s in unique(ps[phased])) if (uniqueN(gt[phased & ps == s]) > 1L) return("trans")
    if (all(phased) && uniqueN(ps) == 1L && uniqueN(gt) == 1L) return("multi_cis")
    return("multi_unphased")
  }
  if (all(af < zcfg$subclonal_af)) return("subclonal")
  "het"
}
zyg <- v[, .(zclass = classify(AF, GT, PS), n_var = .N, z_sum_af = sum(AF), z_max_af = max(AF)), by = .(ModelID, A_entrez)]
zyg[, zyg := fcase(zclass %in% c("hom", "trans"), "bi", zclass == "multi_unphased", "possible_bi", default = "mono")]

# MSI score (default entries)
msi_file <- first_existing(c(file.path(bcfg$raw_dir, "OmicsGlobalSignatures.csv"),
                             "data/processed/benchmark_staging/OmicsGlobalSignatures.csv"))
msi <- if (is.na(msi_file)) data.table(ModelID = character(), MSIScore = numeric()) else {
  g <- fread(msi_file, select = c("ModelID", "IsDefaultEntryForModel", "MSIScore"))
  unique(g[tolower(trimws(IsDefaultEntryForModel)) == "yes", .(ModelID, MSIScore)], by = "ModelID")
}

# agreement with the damaging matrix status
a_zyg <- add_zyg(inputs$a_feat, zyg)
agree <- a_zyg[status > 0, .N, by = .(A_entrez, status, zclass, sum_af_gt_095 = z_sum_af > 0.95)]
agree[, symbol := inputs$symbols$symbol[match(A_entrez, inputs$symbols$entrez)]]
zsave(agree[order(symbol, status, zclass)], "Z01_status_vs_zygosity.csv")
zsave(a_zyg[status > 0, .N, by = .(status, zclass)][order(status, zclass)], "Z01_status_vs_zygosity_all_genes.csv")

zinputs <- list(zyg = zyg, msi = msi, a_zyg = a_zyg, source_file = basename(zfile))
saveRDS(zinputs, file.path(zcfg$cache_dir, "zinputs.rds"), compress = "xz")
message("Zygosity classes for ", uniqueN(zyg$A_entrez), " genes A; MSI scores for ", nrow(msi), " lines")
print(a_zyg[status > 0, .N, by = .(status, zclass)][order(status, zclass)])
