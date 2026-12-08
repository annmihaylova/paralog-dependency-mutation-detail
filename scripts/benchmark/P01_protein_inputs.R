# protein of gene A: read ProCan (long csv in the Cell Model Passports zip) and CCLE (wide Gygi table) for the
# genes A of interest, map lines to DepMap ModelID, one protein entry per gene (the one with most quantified lines)
want <- c("ARID1A", "EP300", "PDS5B", "SMARCA4", "STAG2", "CREBBP")
mh <- names(fread(braw("Model.csv"), nrows = 0L))
mod <- fread(braw("Model.csv"), select = intersect(c("ModelID", "SangerModelID", "CCLEName"), mh))

# ProCan: proteomics_all_*.csv inside the zip; protein_intensity is log2 maxLFQ averaged over replicates
pz <- pcfg$procan_file
inner <- grep("^proteomics_all_.*\\.csv$", unzip(pz, list = TRUE)$Name, value = TRUE)[1]
pc <- fread(cmd = sprintf("unzip -p '%s' '%s'", pz, inner), select = c("uniprot_id", "model_id", "symbol", "protein_intensity"))
pc <- pc[symbol %in% want & is.finite(protein_intensity)]
pick <- pc[, .N, by = .(symbol, uniprot_id)][order(symbol, -N)][, .SD[1], by = symbol]
pc <- merge(pc, pick[, .(symbol, uniprot_id)], by = c("symbol", "uniprot_id"))
pc <- merge(pc, mod[!is.na(SangerModelID) & SangerModelID != "", .(ModelID, model_id = SangerModelID)], by = "model_id")
procan <- pc[, .(protein = mean(protein_intensity)), by = .(ModelID, symbol)][, dataset := "ProCan"]

# CCLE (Nusinow 2020): wide; sample columns "<CCLEName>_TenPxNN"; bridge lines measured twice are averaged
ch <- names(fread(pcfg$ccle_file, nrows = 0L))
scols <- grep("_TenPx[0-9]+$", ch, value = TRUE)
cc <- fread(pcfg$ccle_file, select = c("Gene_Symbol", "Protein_Id", scols))
cc <- cc[Gene_Symbol %in% want]
cc[, n_q := rowSums(!is.na(.SD)), .SDcols = scols]
cc <- cc[order(Gene_Symbol, -n_q)][, .SD[1], by = Gene_Symbol]
cl <- melt(cc[, c("Gene_Symbol", scols), with = FALSE], id.vars = "Gene_Symbol", variable.name = "sample", value.name = "protein")
cl <- cl[is.finite(protein)]
cl[, CCLEName := sub("_TenPx[0-9]+$", "", sample)]
cl <- merge(cl, mod[!is.na(CCLEName) & CCLEName != "", .(ModelID, CCLEName)], by = "CCLEName")
ccle <- cl[, .(protein = mean(protein)), by = .(ModelID, symbol = Gene_Symbol)][, dataset := "CCLE"]

prot <- rbind(procan, ccle)
saveRDS(prot, file.path(pcfg$cache_dir, "protein_long.rds"))
audit <- prot[, .(n_lines = uniqueN(ModelID)), by = .(dataset, symbol)]
audit <- merge(CJ(dataset = c("ProCan", "CCLE"), symbol = want), audit, all.x = TRUE)[is.na(n_lines), n_lines := 0L]
audit[, entry := fifelse(dataset == "ProCan", pick$uniprot_id[match(symbol, pick$symbol)], cc$Protein_Id[match(symbol, cc$Gene_Symbol)])]
psave(audit, "P01_protein_coverage.csv")
psave(data.table(dataset = c("ProCan", "CCLE"),
                 lines_in_file = c(uniqueN(fread(cmd = sprintf("unzip -p '%s' '%s'", pz, inner), select = "model_id")$model_id),
                                   uniqueN(sub("_TenPx[0-9]+$", "", scols))),
                 lines_mapped_to_ModelID = c(uniqueN(procan$ModelID), uniqueN(ccle$ModelID))), "P01_line_mapping.csv")
print(audit)
