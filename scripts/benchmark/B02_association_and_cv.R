# per-pair association and nested-CV ladder, cached per pair so the run can resume

if (!exists("inputs")) inputs <- readRDS(file.path(bcfg$cache_dir, "inputs.rds"))
pair_dir <- file.path(bcfg$cache_dir, "pairs")
dir.create(pair_dir, showWarnings = FALSE)

# build the analysis table for one ordered pair
make_pair_data <- function(a, b) {
  d <- inputs$a_feat[A_entrez == a, !"A_entrez"]
  d <- merge(inputs$models, d, by = "ModelID")
  d[, effect := inputs$eff[ModelID, b]]
  d[, expression_B := inputs$expr_B[ModelID, b]]
  d[, status_B := if (b %in% colnames(inputs$dam_B)) inputs$dam_B[ModelID, b] else NA_real_]
  d <- d[is.finite(effect) & is.finite(expression_B)]
  counts <- table(d$OncotreeLineage)
  d[, lineage_group := factor(ifelse(counts[OncotreeLineage] >= 15, OncotreeLineage, "Other"))]
  d[, `:=`(binary = as.integer(status > 0), status_factor = factor(status, levels = 0:2))]
  setorder(d, ModelID)
  d
}

run_pair <- function(i) {
  p <- inputs$pairs[i]
  out_file <- file.path(pair_dir, paste0(gsub("[^A-Za-z0-9_.-]", "_", p$pair_id), ".rds"))
  if (file.exists(out_file)) return(invisible(out_file))
  res <- tryCatch({
    d <- make_pair_data(p$A_entrez, p$B_entrez)
    n1 <- sum(d$status == 1); n2 <- sum(d$status == 2)
    if (n1 < bcfg$min_status1 || n2 < bcfg$min_status2) stop("too few mutants after joining B")
    # association: category and binary models, clustered by patient
    f_cat <- lm(effect ~ status_factor + expression_A + lineage_group, d)
    f_bin <- lm(effect ~ binary + expression_A + lineage_group, d)
    assoc <- c(cl_coef(f_cat, d$PatientID, c("status_factor1", "status_factor2")),
               cl_coef(f_bin, d$PatientID, "binary"))
    # prediction ladder
    se <- run_ladder_cv(d, bcfg$seed + i * 7L)
    mut <- se[status > 0]
    rmse <- sqrt(colMeans(as.matrix(mut[, names(ladder_formulas), with = FALSE])))
    rmse_all <- sqrt(colMeans(as.matrix(se[, names(ladder_formulas), with = FALSE])))
    var_mut <- mean((mut$y - mean(mut$y))^2)
    list(pair_id = p$pair_id, ok = TRUE,
         info = data.table(n = nrow(d), n0 = sum(d$status == 0), n1 = n1, n2 = n2,
                           n_patients = uniqueN(d$PatientID), sd_mut = sd(mut$y),
                           mean_effect_wt = mean(d[status == 0, effect]),
                           mean_effect_mut = mean(mut$y),
                           n_statusB_mut = sum(d$status > 0 & d$status_B > 0, na.rm = TRUE)),
         assoc = as.data.table(assoc),
         rmse_mut = as.list(rmse), rmse_all = as.list(rmse_all),
         r2_mut = as.list(1 - rmse^2 / var_mut),
         se_mut = mut)
  }, error = function(e) list(pair_id = p$pair_id, ok = FALSE, error = conditionMessage(e)))
  saveRDS(res, out_file)
  invisible(out_file)
}

todo <- seq_len(nrow(inputs$pairs))
t0 <- Sys.time()
message("Running ", length(todo), " pairs on ", bcfg$n_cores, " cores ...")
if (bcfg$n_cores > 1L && .Platform$OS.type == "unix") {
  invisible(parallel::mclapply(todo, run_pair, mc.cores = bcfg$n_cores, mc.preschedule = FALSE))
} else {
  invisible(lapply(todo, run_pair))
}
message("Pairs done in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min")
