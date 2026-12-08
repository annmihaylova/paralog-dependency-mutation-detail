# RNAi validation: per-pair association, CRISPR agreement, independent subset and ladder (cached per pair)
if (!exists("rcfg")) source("scripts/benchmark/R00_config.R")
if (!exists("rinputs")) rinputs <- readRDS(file.path(rcfg$cache_dir, "inputs.rds"))
rpair_dir <- file.path(rcfg$cache_dir, "pairs"); dir.create(rpair_dir, showWarnings = FALSE)

make_rnai_pair <- function(p) {
  a <- p$A_entrez; b <- p$B_entrez
  if (!b %in% colnames(rinputs$rnai)) stop("B not in RNAi matrix")
  if (p$kind == "mut") {
    d <- merge(rinputs$models, rinputs$a_feat[A_entrez == a, !"A_entrez"], by = "ModelID")
  } else {
    d <- merge(rinputs$models, rinputs$d_feat[A_entrez == a, !"A_entrez"], by = "ModelID")
    d <- d[!ModelID %in% rinputs$hd_B[entrez == b, ModelID]]   # B itself deleted
  }
  d[, effect := rinputs$rnai[ModelID, b]]
  d[, expression_B := rinputs$expr_B[ModelID, b]]
  d <- d[is.finite(effect) & is.finite(expression_B)]
  counts <- table(d$OncotreeLineage)
  d[, lineage_group := factor(ifelse(counts[OncotreeLineage] >= 15, OncotreeLineage, "Other"))]
  d[, `:=`(binary = as.integer(status > 0), status_factor = factor(status, levels = 0:2),
           crispr = ModelID %in% rinputs$crispr_lines)]
  setorder(d, ModelID)
  d
}

# one-sided p-value for a coefficient (or contrast) being < 0, cluster-robust by patient
one_sided <- function(est, se, df) pt(est / se, df = df, lower.tail = TRUE)

fit_assoc <- function(d) {
  lin <- if (nlevels(droplevels(d$lineage_group)) > 1L) " + lineage_group" else ""
  f_bin <- lm(as.formula(paste0("effect ~ binary + expression_A", lin)), d)
  f_cat <- lm(as.formula(paste0("effect ~ status_factor + expression_A", lin)), d)
  vb <- vcovCL(f_bin, cluster = d$PatientID, type = "HC1")
  vc <- vcovCL(f_cat, cluster = d$PatientID, type = "HC1")
  b <- coef(f_bin)[["binary"]]; sb <- sqrt(vb["binary", "binary"])
  out <- list(est_binary = b, se_binary = sb, p_binary = 2 * pt(-abs(b / sb), f_bin$df.residual),
              p1_binary = one_sided(b, sb, f_bin$df.residual))
  cc <- coef(f_cat)
  for (s in c("status_factor1", "status_factor2")) if (s %in% names(cc) && !is.na(cc[[s]])) {
    out[[paste0("est_", s)]] <- cc[[s]]; out[[paste0("se_", s)]] <- sqrt(vc[s, s])
  }
  if (all(c("status_factor1", "status_factor2") %in% names(cc)) && !anyNA(cc[c("status_factor1", "status_factor2")])) {
    k <- setNames(numeric(length(cc)), names(cc)); k[c("status_factor2", "status_factor1")] <- c(1, -1)
    dlt <- sum(k * cc); sd_ <- sqrt(drop(t(k) %*% vc[names(cc), names(cc)] %*% k))
    out$diff_s2_s1 <- dlt; out$se_diff_s2_s1 <- sd_; out$p1_diff_s2_s1 <- one_sided(dlt, sd_, f_cat$df.residual)
  }
  out
}

run_rnai_pair <- function(i) {
  p <- rinputs$pairs[i]
  out_file <- file.path(rpair_dir, paste0(gsub("[^A-Za-z0-9_.-]", "_", p$pair_id), ".rds"))
  if (file.exists(out_file)) return(invisible(out_file))
  res <- tryCatch({
    d <- make_rnai_pair(p)
    n1 <- sum(d$status == 1); n2 <- sum(d$status == 2)
    if (n1 + n2 < rcfg$min_mut) stop("too few altered lines in the RNAi cohort")
    info <- data.table(n = nrow(d), n0 = sum(d$status == 0), n1 = n1, n2 = n2,
                       n_patients = uniqueN(d$PatientID), n_no_crispr = sum(!d$crispr),
                       n_mut_no_crispr = sum(!d$crispr & d$status > 0),
                       sd_mut = sd(d[status > 0, effect]),
                       mean_effect_wt = mean(d[status == 0, effect]), mean_effect_mut = mean(d[status > 0, effect]))
    assoc <- fit_assoc(d)
    # agreement with CRISPR in shared lines
    sh <- d[crispr == TRUE & ModelID %in% rownames(rinputs$eff)]
    ce <- if (p$B_entrez %in% colnames(rinputs$eff)) rinputs$eff[sh$ModelID, p$B_entrez] else rep(NA_real_, nrow(sh))
    okc <- is.finite(ce)
    agree <- list(n_shared = sum(okc),
                  r_crispr_rnai = if (sum(okc) >= 10) cor(ce[okc], sh$effect[okc]) else NA_real_)
    # most independent subset: lines without CRISPR data
    ind <- d[crispr == FALSE]
    indep <- list(indep_n = nrow(ind), indep_n_mut = sum(ind$binary))
    if (indep$indep_n_mut >= rcfg$min_indep_mut && nrow(ind) - indep$indep_n_mut >= rcfg$min_indep_mut) {
      fi <- lm(effect ~ binary + expression_A, ind)
      vi <- vcovCL(fi, cluster = ind$PatientID, type = "HC1")
      indep$indep_est_binary <- coef(fi)[["binary"]]; indep$indep_se_binary <- sqrt(vi["binary", "binary"])
      indep$indep_p1_binary <- one_sided(indep$indep_est_binary, indep$indep_se_binary, fi$df.residual)
    }
    out <- list(pair_id = p$pair_id, ok = TRUE, info = info,
                assoc = as.data.table(c(assoc, agree, indep)), cv = FALSE)
    if (n1 >= rcfg$min_cv && n2 >= rcfg$min_cv) {
      se <- run_ladder_cv(d, rcfg$seed + i * 7L, formulas = rladder)
      mut <- se[status > 0]
      rmse <- sqrt(colMeans(as.matrix(mut[, names(rladder), with = FALSE])))
      var_mut <- mean((mut$y - mean(mut$y))^2)
      out$cv <- TRUE
      out$rmse_mut <- as.list(rmse); out$r2_mut <- as.list(1 - rmse^2 / var_mut); out$se_mut <- mut
    }
    out
  }, error = function(e) list(pair_id = p$pair_id, ok = FALSE, error = conditionMessage(e)))
  saveRDS(res, out_file)
  invisible(out_file)
}

todo <- seq_len(nrow(rinputs$pairs))
t0 <- Sys.time()
message("RNAi: running ", length(todo), " pairs on ", bcfg$n_cores, " cores ...")
if (bcfg$n_cores > 1L && .Platform$OS.type == "unix") {
  invisible(parallel::mclapply(todo, run_rnai_pair, mc.cores = bcfg$n_cores, mc.preschedule = FALSE))
} else {
  invisible(lapply(todo, run_rnai_pair))
}
message("RNAi pairs done in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min")
