# deletion-aware benchmark: homozygous deletion calls, gene-A categories, pairs and controls
# plan: scripts/benchmark/PLAN_deletions.md

source("scripts/benchmark/D00_config.R")

models <- fread(braw("Model.csv"), select = c("ModelID", "PatientID", "OncotreeLineage"))
models[trimws(OncotreeLineage) == "", OncotreeLineage := NA_character_]
models[is.na(PatientID) | trimws(PatientID) == "", PatientID := paste0("unknown_", ModelID)]

dam <- read_entrez_matrix(braw("OmicsSomaticMutationsMatrixDamaging.csv"))
eff <- read_entrez_matrix(braw("CRISPRGeneEffect.csv"))
expr <- read_entrez_matrix(braw(c("OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv",
                                  "OmicsExpressionProteinCodingGenesTPMLogp1.csv")))
symbols <- unique(rbindlist(lapply(list(dam, eff, expr), function(m)
  data.table(entrez = names(attr(m, "symbol")), symbol = unname(attr(m, "symbol"))))), by = "entrez")

# raw HD calls: relative CN < 0.3 in default entries (precomputed file, or computed from the full CN matrix)
hd_file <- file.path(bcfg$raw_dir, "hd_calls_cn_below_0.3.csv.gz")
if (file.exists(hd_file)) {
  hd_raw <- fread(hd_file, colClasses = list(character = "entrez"))[, .(ModelID, entrez)]
  cn_lines <- fread(file.path(bcfg$raw_dir, "cn_default_lines.csv"))$ModelID
} else {
  cn <- read_entrez_matrix(braw("OmicsCNGeneWGS.csv"))
  cn_lines <- rownames(cn)
  w <- which(cn < dcfg$hd_cn, arr.ind = TRUE)
  hd_raw <- data.table(ModelID = rownames(cn)[w[, 1]], entrez = colnames(cn)[w[, 2]])
  rm(cn)
}
hd_raw <- unique(hd_raw[ModelID %in% cn_lines])

# gene-level confidence (De Kegel et al. 2021): >= 3 HD lines and lower expression in HD lines
expr_lines <- intersect(rownames(expr), cn_lines)
conf <- hd_raw[, .(n_hd = uniqueN(ModelID)), by = entrez][n_hd >= dcfg$min_hd_lines & entrez %in% colnames(expr)]
conf <- rbindlist(lapply(conf$entrez, function(g) {
  x <- expr[expr_lines, g]; del <- expr_lines %in% hd_raw[entrez == g, ModelID]
  a <- x[del & is.finite(x)]; b <- x[!del & is.finite(x)]
  if (length(a) < 2L || length(b) < 2L || sd(c(a, b)) == 0) return(NULL)
  tt <- t.test(a, b, var.equal = TRUE)
  data.table(entrez = g, n_hd = length(a), expr_hd = mean(a), expr_other = mean(b),
             tstat = unname(tt$statistic), pval = tt$p.value)
}))
conf[, confident := pval < 0.05 & tstat < 0]
hd <- hd_raw[entrez %in% conf[confident == TRUE, entrez]]
dsave(conf[, symbol := symbols$symbol[match(entrez, symbols$entrez)]], "D01_hd_gene_confidence.csv")

base_lines <- Reduce(intersect, list(rownames(dam), rownames(eff), rownames(expr), cn_lines,
                                     models[!is.na(OncotreeLineage), ModelID]))

# status-0 lines with LikelyLoF variants are excluded, as in the first benchmark
v <- fread(braw("OmicsSomaticMutations.csv"), select = c("ModelID", "EntrezGeneID", "LikelyLoF", "IsDefaultEntryForModel"))
v <- v[tolower(as.character(LikelyLoF)) %in% c("true", "t", "yes", "1") &
         tolower(trimws(IsDefaultEntryForModel)) == "yes"]
v[, entrez := as.character(EntrezGeneID)]
lof_pairs <- unique(v[, .(ModelID, entrez)])

# paralog universe, both directions
par_all <- fread(bcfg$paralog_file)
par_all[, `:=`(A1_entrez = as.character(A1_entrez), A2_entrez = as.character(A2_entrez))]
par <- par_all[min_sequence_identity >= bcfg$min_identity]
ordered <- rbind(
  par[, .(A = A1, B = A2, A_entrez = A1_entrez, B_entrez = A2_entrez, min_sequence_identity,
          closest, WGD, family_size, in_same_complex, interact, screen_SL)],
  par[, .(A = A2, B = A1, A_entrez = A2_entrez, B_entrez = A1_entrez, min_sequence_identity,
          closest, WGD, family_size, in_same_complex, interact, screen_SL)])

# gene-A categories over base lines
cand_A <- intersect(intersect(unique(ordered$A_entrez), colnames(dam)), colnames(expr))
hd_base <- hd[ModelID %in% base_lines]
st <- dam[base_lines, cand_A, drop = FALSE]
n_complete <- colSums(st == 2, na.rm = TRUE)
n_hd <- hd_base[entrez %in% cand_A, .N, by = entrez]
n_complete[n_hd$entrez] <- n_complete[n_hd$entrez] + n_hd$N  # upper bound before overlap removal
cand_A <- names(n_complete)[n_complete >= dcfg$min_complete]

a_feat <- rbindlist(lapply(cand_A, function(a) {
  d <- data.table(ModelID = base_lines, A_entrez = a, mut3 = dam[base_lines, a], expression_A = expr[base_lines, a])
  d[, hd := as.integer(ModelID %in% hd_base[entrez == a, ModelID])]
  d <- d[mut3 %in% 0:2 & is.finite(expression_A)]
  d <- d[!(mut3 == 0 & hd == 0 & ModelID %in% lof_pairs[entrez == a, ModelID])]
  d[, cat4 := fifelse(hd == 1L, "HD", c("intact", "partial", "complete_mut")[mut3 + 1L])]
  d
}))
a_counts <- a_feat[, .(n = .N, partial = sum(cat4 == "partial"), complete_mut = sum(cat4 == "complete_mut"),
                       HD = sum(cat4 == "HD")), by = A_entrez]
a_counts[, `:=`(complete = complete_mut + HD, symbol = symbols$symbol[match(A_entrez, symbols$entrez)])]
genes_A <- a_counts[complete >= dcfg$min_complete, A_entrez]
dsave(a_counts[order(-complete)], "D01_geneA_counts.csv")

pairs <- unique(ordered[A_entrez %in% genes_A & B_entrez %in% colnames(eff) & B_entrez %in% colnames(expr)],
                by = c("A_entrez", "B_entrez"))
pairs[, type := "paralog"]

eff_sd <- data.table(B_entrez = colnames(eff), sd = apply(eff[base_lines, , drop = FALSE], 2, sd, na.rm = TRUE))
eff_sd <- eff_sd[is.finite(sd) & B_entrez %in% colnames(expr)]
eff_sd[, decile := cut(sd, unique(quantile(sd, 0:10 / 10)), include.lowest = TRUE, labels = FALSE)]
set.seed(dcfg$seed)
controls <- rbindlist(lapply(sort(unique(pairs$A_entrez)), function(a) {
  excluded <- unique(c(a, par_all[A1_entrez == a, A2_entrez], par_all[A2_entrez == a, A1_entrez]))
  target_dec <- eff_sd[B_entrez %in% pairs[A_entrez == a, B_entrez], decile]
  pool <- eff_sd[!B_entrez %in% excluded]
  picks <- character(0)
  for (k in seq_len(bcfg$n_controls_per_A)) {
    dec <- target_dec[sample.int(length(target_dec), 1L)]
    cand <- setdiff(pool[decile == dec, B_entrez], picks)
    if (!length(cand)) cand <- setdiff(pool$B_entrez, picks)
    picks <- c(picks, cand[sample.int(length(cand), 1L)])
  }
  data.table(A_entrez = a, B_entrez = picks)
}))
controls[, `:=`(A = symbols$symbol[match(A_entrez, symbols$entrez)],
                B = symbols$symbol[match(B_entrez, symbols$entrez)], type = "control")]
all_pairs <- rbind(pairs, controls, fill = TRUE)
all_pairs[, pair_id := paste(type, A, B, sep = "|")]
if (bcfg$pair_limit > 0L) all_pairs <- all_pairs[seq_len(min(.N, bcfg$pair_limit))]

b_needed <- unique(all_pairs$B_entrez)
dinputs <- list(models = models[ModelID %in% base_lines], a_feat = a_feat[A_entrez %in% unique(all_pairs$A_entrez)],
                eff = eff[base_lines, b_needed, drop = FALSE], expr_B = expr[base_lines, b_needed, drop = FALSE],
                hd_B = hd_base[entrez %in% b_needed], pairs = all_pairs, symbols = symbols)
saveRDS(dinputs, file.path(dcfg$cache_dir, "inputs.rds"), compress = "xz")
dsave(all_pairs, "D01_pairs.csv")
message(sprintf("Confident HD genes: %d; genes A: %d; paralog pairs: %d; controls: %d",
                sum(conf$confident), length(unique(pairs$A_entrez)), nrow(pairs), nrow(controls)))
rm(dam, eff, expr); invisible(gc())
