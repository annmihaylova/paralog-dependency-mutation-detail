# load DepMap 26Q3, build gene-A features, eligible paralog pairs and matched controls

models <- fread(braw("Model.csv"), select = c("ModelID", "PatientID", "OncotreeLineage"))
models[trimws(OncotreeLineage) == "", OncotreeLineage := NA_character_]
models[is.na(PatientID) | trimws(PatientID) == "", PatientID := paste0("unknown_", ModelID)]
if (anyDuplicated(models$ModelID)) stop("Duplicate ModelID in Model.csv")

message("Reading damaging matrix, CRISPR effects and expression ...")
dam <- read_entrez_matrix(braw("OmicsSomaticMutationsMatrixDamaging.csv"))
eff <- read_entrez_matrix(braw("CRISPRGeneEffect.csv"))
expr <- read_entrez_matrix(braw(c("OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv",
                                  "OmicsExpressionProteinCodingGenesTPMLogp1.csv")))
symbols <- unique(rbindlist(lapply(list(dam, eff, expr), function(m)
  data.table(entrez = names(attr(m, "symbol")), symbol = unname(attr(m, "symbol"))))), by = "entrez")

# lines with every data type needed by any pair
base_lines <- Reduce(intersect, list(rownames(dam), rownames(eff), rownames(expr),
                                     models[!is.na(OncotreeLineage), ModelID]))

# paralog universe: both directions of every pair above the identity threshold
par_all <- fread(bcfg$paralog_file)
par_all[, `:=`(A1_entrez = as.character(A1_entrez), A2_entrez = as.character(A2_entrez))]
par <- par_all[min_sequence_identity >= bcfg$min_identity]
ordered <- rbind(
  par[, .(A = A1, B = A2, A_entrez = A1_entrez, B_entrez = A2_entrez, min_sequence_identity,
          closest, WGD, family_size, in_same_complex, interact, screen_SL)],
  par[, .(A = A2, B = A1, A_entrez = A2_entrez, B_entrez = A1_entrez, min_sequence_identity,
          closest, WGD, family_size, in_same_complex, interact, screen_SL)])

# genes A with enough status-1 and status-2 lines among base lines
cand_A <- intersect(unique(ordered$A_entrez), colnames(dam))
st <- dam[base_lines, cand_A, drop = FALSE]
counts <- data.table(A_entrez = cand_A, n1 = colSums(st == 1, na.rm = TRUE), n2 = colSums(st == 2, na.rm = TRUE))
cand_A <- counts[n1 >= bcfg$min_status1 & n2 >= bcfg$min_status2, A_entrez]
message(length(cand_A), " candidate genes A before copy-number and variant filters")

cn <- read_entrez_matrix(braw(c("OmicsCNGeneWGS.csv", "OmicsCNGene.csv")), keep_entrez = as.integer(cand_A))

# likely-LoF variant details for candidate genes A
vpath <- braw("OmicsSomaticMutations.csv")
vh <- names(fread(vpath, nrows = 0L))
pick <- function(opts, req = TRUE) { h <- intersect(opts, vh); if (length(h)) h[1] else if (req) stop("Missing: ", paste(opts, collapse = "/")) else NULL }
c_id <- pick("ModelID"); c_ent <- pick(c("EntrezGeneID", "Entrez_Gene_Id", "EntrezID"), FALSE)
c_sym <- pick(c("HugoSymbol", "Hugo_Symbol", "GeneSymbol")); c_af <- pick(c("AF", "AlleleFraction", "VAF"))
c_type <- pick(c("VariantInfo", "VariantClassification", "Variant_Classification", "MolecularConsequence"))
c_lof <- pick(c("LikelyLoF", "IsLikelyLoF")); c_def <- pick("IsDefaultEntryForModel", FALSE)
v <- fread(vpath, select = unique(c(c_id, c_ent, c_sym, c_af, c_type, c_lof, c_def)), showProgress = FALSE)
if (!is.null(c_def)) v <- v[tolower(trimws(as.character(get(c_def)))) == "yes"]
v <- v[tolower(as.character(get(c_lof))) %in% c("true", "t", "yes", "1")]
if (!is.null(c_ent)) {
  v[, A_entrez := as.character(get(c_ent))]
} else {
  v <- merge(v, symbols[, .(A_entrez = entrez, s = symbol)], by.x = c_sym, by.y = "s")
}
v <- v[A_entrez %in% cand_A]
setnames(v, c(c_id, c_af, c_type), c("ModelID", "vaf", "type"))
v[, vaf := suppressWarnings(as.numeric(vaf))]
if (any(v$vaf < 0 | v$vaf > 1, na.rm = TRUE)) stop("Allele fraction outside [0, 1]")
v[, type := tolower(as.character(type))]
v[, truncating := as.integer(grepl("frame.?shift|nonsense|stop.?gain", type))]
v[, splice := as.integer(grepl("splice.?(site|donor|acceptor)", type))]
vs <- v[, .(n_lof = .N, max_vaf = if (all(is.na(vaf))) NA_real_ else max(vaf, na.rm = TRUE),
            sum_af = if (anyNA(vaf)) NA_real_ else sum(vaf),
            n_truncating = sum(truncating), n_splice = sum(splice)), by = .(ModelID, A_entrez)]

# one long table of gene-A features with the step-01 exclusion rules
a_feat <- rbindlist(lapply(cand_A, function(a) {
  if (!a %in% colnames(cn) || !a %in% colnames(expr)) return(NULL)
  lines <- intersect(base_lines, rownames(cn))
  d <- data.table(ModelID = lines, A_entrez = a, status = dam[lines, a],
                  expression_A = expr[lines, a], copy_number_A = cn[lines, a])
  d <- merge(d, vs[A_entrez == a, !"A_entrez"], by = "ModelID", all.x = TRUE)
  for (nm in c("n_lof", "max_vaf", "sum_af", "n_truncating", "n_splice"))
    set(d, which(d$status == 0 & is.na(d[[nm]])), nm, 0)
  d <- d[status %in% 0:2 & !(status == 0 & n_lof > 0)]
  d[complete.cases(d[, .(status, expression_A, copy_number_A, max_vaf, n_lof, n_truncating, n_splice)])]
}))
a_counts <- a_feat[, .(n = .N, n1 = sum(status == 1), n2 = sum(status == 2)), by = A_entrez]
genes_A <- a_counts[n1 >= bcfg$min_status1 & n2 >= bcfg$min_status2, A_entrez]

# eligible paralog pairs: B screened and expressed-matrix present
pairs <- ordered[A_entrez %in% genes_A & B_entrez %in% colnames(eff) & B_entrez %in% colnames(expr)]
pairs <- unique(pairs, by = c("A_entrez", "B_entrez"))
pairs[, type := "paralog"]

# matched random controls: non-paralog targets drawn by decile of effect SD
eff_sd <- data.table(B_entrez = colnames(eff), sd = apply(eff[base_lines, , drop = FALSE], 2, sd, na.rm = TRUE))
eff_sd <- eff_sd[is.finite(sd) & B_entrez %in% colnames(expr)]
eff_sd[, decile := cut(sd, unique(quantile(sd, 0:10 / 10)), include.lowest = TRUE, labels = FALSE)]
set.seed(bcfg$seed)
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

# compact inputs for later steps (no raw files needed after this point)
b_needed <- unique(all_pairs$B_entrez)
inputs <- list(
  models = models[ModelID %in% base_lines],
  a_feat = a_feat[A_entrez %in% unique(all_pairs$A_entrez)],
  eff = eff[base_lines, b_needed, drop = FALSE],
  expr_B = expr[base_lines, b_needed, drop = FALSE],
  dam_B = dam[base_lines, intersect(b_needed, colnames(dam)), drop = FALSE],
  pairs = all_pairs, symbols = symbols, release = bcfg$release
)
saveRDS(inputs, file.path(bcfg$cache_dir, "inputs.rds"), compress = "xz")
bsave(a_counts[, symbol := symbols$symbol[match(A_entrez, symbols$entrez)]], "B01_geneA_counts.csv")
bsave(all_pairs, "B01_pairs.csv")
message(sprintf("Genes A: %d; paralog pairs: %d; controls: %d",
                length(unique(pairs$A_entrez)), nrow(pairs), nrow(controls)))
rm(dam, eff, expr, cn, v); invisible(gc())
