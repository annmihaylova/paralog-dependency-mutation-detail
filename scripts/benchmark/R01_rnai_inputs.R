# RNAi validation: read DEMETER2 RNAi, rebuild gene-A features on RNAi lines, fix the pair list
if (!exists("rcfg")) source("scripts/benchmark/R00_config.R")
if (!file.exists(rcfg$rnai_file)) stop("RNAi file not found: ", rcfg$rnai_file,
                                       "\nDownload https://ndownloader.figshare.com/files/16718888 and save it there.")

# pairs fixed by the CRISPR benchmark (labels come from CRISPR, not from RNAi)
main <- fread(file.path(rcfg$bench_table_dir, "B03_pair_results.csv"),
              colClasses = list(character = c("A_entrez", "B_entrez")))
main <- main[, .(pair_id, A, B, A_entrez, B_entrez, type, screen_SL, min_sequence_identity,
                 crispr_signal = signal, crispr_est_binary = est_binary, crispr_q_binary = q_binary,
                 crispr_est_s1 = est_status_factor1, crispr_est_s2 = est_status_factor2,
                 crispr_G_category = G_category, crispr_G_paralog_expr = G_paralog_expr,
                 crispr_sd_mut = sd_mut, kind = "mut")]

mh <- names(fread(braw("Model.csv"), nrows = 0L))
models <- fread(braw("Model.csv"), select = intersect(c("ModelID", "PatientID", "OncotreeLineage", "CCLEName"), mh))
models[trimws(OncotreeLineage) == "", OncotreeLineage := NA_character_]
models[is.na(PatientID) | trimws(PatientID) == "", PatientID := paste0("unknown_", ModelID)]

message("Reading damaging matrix and expression ...")
dam <- read_entrez_matrix(braw("OmicsSomaticMutationsMatrixDamaging.csv"))
expr <- read_entrez_matrix(braw(c("OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv",
                                  "OmicsExpressionProteinCodingGenesTPMLogp1.csv")))
symbols <- unique(rbindlist(lapply(list(dam, expr), function(m)
  data.table(entrez = names(attr(m, "symbol")), symbol = unname(attr(m, "symbol"))))), by = "entrez")
sym2ent <- function(s) { e <- symbols$entrez[match(s, symbols$symbol)]; if (anyNA(e)) stop("Unknown gene: ", s[is.na(e)]); e }

sec <- copy(rcfg$secondary)
sec[, `:=`(A_entrez = sym2ent(A), B_entrez = sym2ent(B), type = "secondary",
           pair_id = paste("secondary", A, B, sep = "|"))]
pairs <- rbind(main, sec[, .(pair_id, A, B, A_entrez, B_entrez, type, kind, source)], fill = TRUE)
b_needed <- unique(pairs$B_entrez)

# RNAi matrix: first column = cell line id, genes as "SYMBOL (Entrez)"
message("Reading RNAi ...")
rh <- names(fread(rcfg$rnai_file, nrows = 0L, check.names = FALSE))
r_ent <- suppressWarnings(as.integer(sub(".*\\((\\d+)\\)$", "\\1", rh)))
gcols <- which(grepl("\\(\\d+\\)$", rh) & !is.na(r_ent))
if (!length(gcols)) stop("No 'SYMBOL (Entrez)' columns in the RNAi file")
rnai_all_genes <- unique(as.character(r_ent[gcols]))
keep <- gcols[as.character(r_ent[gcols]) %in% b_needed]
rd <- fread(rcfg$rnai_file, select = c(1L, keep), check.names = FALSE, showProgress = FALSE)
rid <- as.character(rd[[1]]); rd[, 1 := NULL]
rnai <- as.matrix(rd); storage.mode(rnai) <- "double"
colnames(rnai) <- as.character(r_ent[keep])
rnai <- rnai[, !duplicated(colnames(rnai)), drop = FALSE]
id_audit <- data.table(rnai_rows = length(rid), id_type = if (mean(grepl("^ACH-", rid)) > 0.9) "ACH" else "CCLE name")
if (id_audit$id_type == "CCLE name") {   # older layout: map CCLE names to ModelID
  if (!"CCLEName" %in% names(models)) stop("RNAi rows are CCLE names but Model.csv has no CCLEName")
  rid <- models$ModelID[match(rid, models$CCLEName)]
}
id_audit[, `:=`(matched_to_model = sum(rid %in% models$ModelID), duplicated_ids = sum(duplicated(rid[!is.na(rid)])))]
ok <- !is.na(rid) & rid %in% models$ModelID & !duplicated(rid)
rnai <- rnai[ok, , drop = FALSE]; rownames(rnai) <- rid[ok]
rnai <- rnai[rowSums(is.finite(rnai)) > 0, , drop = FALSE]

# CRISPR effect of the same genes B (for agreement and the independent subset)
eff <- read_entrez_matrix(braw("CRISPRGeneEffect.csv"), keep_entrez = as.integer(b_needed))
crispr_lines <- rownames(eff)

genes_A_mut <- unique(pairs[kind == "mut", A_entrez])
cn <- read_entrez_matrix(braw(c("OmicsCNGeneWGS.csv", "OmicsCNGene.csv")), keep_entrez = as.integer(genes_A_mut))
base_lines <- Reduce(intersect, list(rownames(rnai), rownames(dam), rownames(expr), rownames(cn),
                                     models[!is.na(OncotreeLineage), ModelID]))
message(length(base_lines), " RNAi lines with all omics; ", sum(!base_lines %in% crispr_lines), " of them without CRISPR")

# likely-LoF variant details (same rules as B01)
v <- fread(braw("OmicsSomaticMutations.csv"),
           select = c("ModelID", "EntrezGeneID", "AF", "VariantInfo", "LikelyLoF", "IsDefaultEntryForModel"), showProgress = FALSE)
v <- v[tolower(as.character(LikelyLoF)) %in% c("true", "t", "yes", "1") & tolower(trimws(IsDefaultEntryForModel)) == "yes"]
v[, `:=`(A_entrez = as.character(EntrezGeneID), vaf = suppressWarnings(as.numeric(AF)), type = tolower(VariantInfo))]
lof_pairs <- unique(v[, .(ModelID, entrez = A_entrez)])
v <- v[A_entrez %in% genes_A_mut]
v[, `:=`(truncating = as.integer(grepl("frame.?shift|nonsense|stop.?gain", type)),
         splice = as.integer(grepl("splice.?(site|donor|acceptor)", type)))]
vs <- v[, .(n_lof = .N, max_vaf = if (all(is.na(vaf))) NA_real_ else max(vaf, na.rm = TRUE),
            n_truncating = sum(truncating), n_splice = sum(splice)), by = .(ModelID, A_entrez)]

a_feat <- rbindlist(lapply(genes_A_mut, function(a) {
  if (!a %in% colnames(cn) || !a %in% colnames(expr) || !a %in% colnames(dam)) return(NULL)
  d <- data.table(ModelID = base_lines, A_entrez = a, status = dam[base_lines, a],
                  expression_A = expr[base_lines, a], copy_number_A = cn[base_lines, a])
  d <- merge(d, vs[A_entrez == a, !"A_entrez"], by = "ModelID", all.x = TRUE)
  for (nm in c("n_lof", "max_vaf", "n_truncating", "n_splice"))
    set(d, which(d$status == 0 & is.na(d[[nm]])), nm, 0)
  d <- d[status %in% 0:2 & !(status == 0 & n_lof > 0)]
  d[complete.cases(d[, .(status, expression_A, copy_number_A, max_vaf, n_lof, n_truncating, n_splice)])]
}))

# deletion-kind secondary pairs: HD calls with the gene-level confidence rule of PLAN_deletions.md
del <- pairs[kind == "del"]
hd_genes <- unique(c(del$A_entrez, del$B_entrez))
hd_file <- file.path(bcfg$raw_dir, "hd_calls_cn_below_0.3.csv.gz")
if (file.exists(hd_file)) {
  hd_raw <- fread(hd_file, colClasses = list(character = "entrez"))[entrez %in% hd_genes, .(ModelID, entrez)]
  cn_lines <- fread(file.path(bcfg$raw_dir, "cn_default_lines.csv"))$ModelID
} else {
  cnh <- read_entrez_matrix(braw("OmicsCNGeneWGS.csv"), keep_entrez = as.integer(hd_genes))
  cn_lines <- rownames(cnh); w <- which(cnh < rcfg$hd_cn, arr.ind = TRUE)
  hd_raw <- data.table(ModelID = rownames(cnh)[w[, 1]], entrez = colnames(cnh)[w[, 2]])
}
hd_raw <- unique(hd_raw[ModelID %in% cn_lines])
expr_lines <- intersect(rownames(expr), cn_lines)
hd_conf <- rbindlist(lapply(hd_genes, function(g) {
  dl <- expr_lines %in% hd_raw[entrez == g, ModelID]; x <- expr[expr_lines, g]
  if (sum(dl) < rcfg$min_hd_lines) return(data.table(entrez = g, n_hd = sum(dl), confident = FALSE))
  tt <- t.test(x[dl], x[!dl], var.equal = TRUE)
  data.table(entrez = g, n_hd = sum(dl), tstat = unname(tt$statistic), pval = tt$p.value,
             confident = tt$p.value < 0.05 && tt$statistic < 0)
}), fill = TRUE)
hd <- hd_raw[entrez %in% hd_conf[confident == TRUE, entrez]]
del_lines <- intersect(base_lines, cn_lines)
d_feat <- rbindlist(lapply(unique(del$A_entrez), function(a) {
  d <- data.table(ModelID = del_lines, A_entrez = a, mut3 = dam[del_lines, a], expression_A = expr[del_lines, a])
  d[, hd := as.integer(ModelID %in% hd[entrez == a, ModelID])]
  d <- d[mut3 %in% 0:2 & is.finite(expression_A)]
  d <- d[!(mut3 == 0 & hd == 0 & ModelID %in% lof_pairs[entrez == a, ModelID])]
  d[, status := fifelse(hd == 1L | mut3 == 2, 2L, as.integer(mut3))]   # intact / partial / complete loss
  d
}))

rinputs <- list(models = models[ModelID %in% base_lines, .(ModelID, PatientID, OncotreeLineage)],
                a_feat = a_feat, d_feat = d_feat, hd_B = hd[entrez %in% b_needed],
                rnai = rnai[base_lines, intersect(b_needed, colnames(rnai)), drop = FALSE],
                eff = eff, expr_B = expr[base_lines, intersect(b_needed, colnames(expr)), drop = FALSE],
                crispr_lines = crispr_lines, pairs = pairs, symbols = symbols, release = bcfg$release,
                rnai_source = rcfg$rnai_source)
saveRDS(rinputs, file.path(rcfg$cache_dir, "inputs.rds"), compress = "xz")

id_audit[, `:=`(lines_with_all_omics = length(base_lines),
                lines_without_crispr = sum(!base_lines %in% crispr_lines),
                rnai_genes = length(rnai_all_genes),
                pair_B_genes_in_rnai = sum(b_needed %in% colnames(rnai)), pair_B_genes = length(b_needed))]
rsave(id_audit, "R01_input_audit.csv")
rsave(hd_conf[, symbol := symbols$symbol[match(entrez, symbols$entrez)]], "R01_hd_confidence_secondary.csv")
print(id_audit)
rm(dam, expr, cn, v); invisible(gc())
