# optional small input files, written next to the raw DepMap files (needs B00_setup.R for bcfg and helpers)
# The benchmark steps read these files when they exist and otherwise compute the same inputs from the full release
# files, so this script is only needed to move a compact copy of the inputs to another machine.
#   OmicsSomaticMutations_LoF_zyg.csv.gz   LikelyLoF rows of OmicsSomaticMutations.csv (all profiles), read by Z01
#   hd_calls_cn_below_0.3.csv.gz           ModelID x gene cells with relative CN < 0.3, default entries, read by D01 and R01
#   cn_default_lines.csv                   ModelIDs with a default WGS copy-number profile, read by D01 and R01
# source("scripts/benchmark/B00_setup.R"); source("scripts/benchmark/S01_optional_prefilter.R")
hd_threshold <- 0.3   # same value as dcfg$hd_cn and rcfg$hd_cn; it is part of the file name

vpath <- braw("OmicsSomaticMutations.csv")
vh <- names(fread(vpath, nrows = 0L))
keep <- intersect(c("ModelID", "IsDefaultEntryForModel", "EntrezGeneID", "HugoSymbol", "AF", "GT", "PS",
                    "VariantInfo", "LikelyLoF"), vh)
v <- fread(vpath, select = keep, colClasses = list(character = intersect(c("GT", "PS"), vh)), showProgress = FALSE)
v <- v[tolower(as.character(LikelyLoF)) %in% c("true", "t", "yes", "1")]
fwrite(v, file.path(bcfg$raw_dir, "OmicsSomaticMutations_LoF_zyg.csv.gz"))

cn <- read_entrez_matrix(braw("OmicsCNGeneWGS.csv"))
w <- which(cn < hd_threshold, arr.ind = TRUE)
hd <- data.table(ModelID = rownames(cn)[w[, 1]], entrez = colnames(cn)[w[, 2]])
fwrite(hd, file.path(bcfg$raw_dir, sprintf("hd_calls_cn_below_%s.csv.gz", hd_threshold)))
fwrite(data.table(ModelID = rownames(cn)), file.path(bcfg$raw_dir, "cn_default_lines.csv"))
message(sprintf("Prefilter: %d LikelyLoF rows, %d cells with CN < %s in %d default profiles",
                nrow(v), nrow(hd), hd_threshold, nrow(cn)))
rm(v, cn, w, hd); invisible(gc())
