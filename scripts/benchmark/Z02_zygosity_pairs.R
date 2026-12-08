# zygosity: per-pair association (Z1, Z2, Z5), prediction ladder (Z4), RNAi (Z7); cached per pair
if (!exists("zinputs")) zinputs <- readRDS(file.path(zcfg$cache_dir, "zinputs.rds"))
zpair_dir <- file.path(zcfg$cache_dir, "pairs"); dir.create(zpair_dir, showWarnings = FALSE)
zlevels <- c("wt", "mono", "possible_bi", "bi")
zladder <- list(
  K = ~ expression_A + lineage_group,
  B = ~ status_factor + expression_A + lineage_group,
  Z = ~ zyg + expression_A + lineage_group,
  E = ~ status_factor + expression_A + expression_B + lineage_group,
  ZE = ~ zyg + expression_A + expression_B + lineage_group
)
signal_ids <- fread(file.path(bcfg$table_dir, "B03_pair_results.csv"))[signal == TRUE, pair_id]

# one pair's table: CRISPR (inputs) or RNAi (rinputs) outcome, zygosity attached
make_zpair <- function(a, b, src = c("crispr", "rnai")) {
  src <- match.arg(src)
  if (src == "crispr") {
    d <- merge(inputs$models, zinputs$a_zyg[A_entrez == a, !"A_entrez"], by = "ModelID")
    d[, effect := inputs$eff[ModelID, b]]; d[, expression_B := inputs$expr_B[ModelID, b]]
  } else {
    ri <- zinputs$rnai
    d <- merge(ri$models, ri$a_zyg[A_entrez == a, !"A_entrez"], by = "ModelID")
    if (!b %in% colnames(ri$rnai)) stop("B not in RNAi")
    d[, effect := ri$rnai[ModelID, b]]; d[, expression_B := ri$expr_B[ModelID, b]]
  }
  d <- d[is.finite(effect) & is.finite(expression_B)]
  d <- merge(d, zinputs$msi, by = "ModelID", all.x = TRUE)
  counts <- table(d$OncotreeLineage)
  d[, lineage_group := factor(ifelse(counts[OncotreeLineage] >= 15, OncotreeLineage, "Other"))]
  d[, `:=`(binary = as.integer(status > 0), status_factor = factor(status, levels = 0:2),
           zyg = factor(zyg, levels = zlevels))]
  setorder(d, ModelID)
  d
}

# association with the zygosity factor; levels with < min_level lines are dropped from the fit
zfit <- function(d, extra = "") {
  keep_lv <- names(which(table(d$zyg) >= zcfg$min_level))
  d <- d[zyg %in% keep_lv]; d[, zyg := droplevels(zyg)]
  lin <- if (nlevels(droplevels(d$lineage_group)) > 1L) " + lineage_group" else ""
  f <- lm(as.formula(paste0("effect ~ zyg + expression_A", lin, extra)), d)
  V <- vcovCL(f, cluster = d$PatientID, type = "HC1"); cf <- coef(f)
  out <- list(n_fit = nrow(d))
  for (lv in c("mono", "possible_bi", "bi")) {
    nm <- paste0("zyg", lv)
    out[[paste0("n_", lv)]] <- sum(d$zyg == lv)
    if (nm %in% names(cf) && !is.na(cf[[nm]])) {
      out[[paste0("est_", lv)]] <- cf[[nm]]; out[[paste0("se_", lv)]] <- sqrt(V[nm, nm])
    }
  }
  if (all(c("zygbi", "zygmono") %in% names(cf))) {
    k <- setNames(numeric(length(cf)), names(cf)); k[c("zygbi", "zygmono")] <- c(1, -1)
    out$diff_bi_mono <- sum(k * cf); out$se_diff_bi_mono <- sqrt(drop(t(k) %*% V[names(cf), names(cf)] %*% k))
    out$p1_diff_bi_mono <- pt(out$diff_bi_mono / out$se_diff_bi_mono, f$df.residual)
  }
  out
}

# Z2: position of possible_bi between mono (0) and bi (1), with patient bootstrap
z2_position <- function(d, reps) {
  pos <- function(x) {
    r <- tryCatch(zfit(x), error = function(e) NULL)
    if (is.null(r) || is.null(r$est_bi) || is.null(r$est_mono) || is.null(r$est_possible_bi)) return(NA_real_)
    (r$est_possible_bi - r$est_mono) / (r$est_bi - r$est_mono)
  }
  est <- pos(d)
  pat <- unique(d$PatientID); idx <- split(seq_len(nrow(d)), d$PatientID)[pat]
  draws <- replicate(reps, pos(d[unlist(idx[sample.int(length(pat), length(pat), TRUE)], use.names = FALSE)]))
  list(pos_possible_bi = est, pos_lo = unname(quantile(draws, 0.025, na.rm = TRUE)),
       pos_hi = unname(quantile(draws, 0.975, na.rm = TRUE)))
}

run_zpair <- function(i) {
  p <- inputs$pairs[i]
  out_file <- file.path(zpair_dir, paste0(gsub("[^A-Za-z0-9_.-]", "_", p$pair_id), ".rds"))
  if (file.exists(out_file)) return(invisible(out_file))
  res <- tryCatch({
    d <- make_zpair(p$A_entrez, p$B_entrez, "crispr")
    if (sum(d$status == 1) < bcfg$min_status1 || sum(d$status == 2) < bcfg$min_status2) stop("too few mutants")
    is_signal <- p$pair_id %in% signal_ids
    out <- list(pair_id = p$pair_id, ok = TRUE, signal = is_signal,
                counts = d[, .N, by = .(status, zclass)], assoc = as.data.table(zfit(d)))
    se <- run_ladder_cv(d, zcfg$seed + i * 7L, formulas = zladder)
    mut <- se[status > 0]
    out$rmse_mut <- as.list(sqrt(colMeans(as.matrix(mut[, names(zladder), with = FALSE]))))
    out$se_mut <- mut
    if (is_signal) {
      set.seed(zcfg$seed + i)
      out$z2 <- as.data.table(z2_position(d, zcfg$boot))
      dm <- d[is.finite(MSIScore)]
      out$msi_cov <- as.data.table(zfit(dm, " + MSIScore"))
      out$msi_excl <- as.data.table(zfit(d[!(is.finite(MSIScore) & MSIScore >= zcfg$msi_high)]))
      out$n_msi_high_mut <- sum(d$status > 0 & is.finite(d$MSIScore) & d$MSIScore >= zcfg$msi_high)
      out$lines <- d[status > 0, .(ModelID, status, zclass, zyg, z_sum_af, z_max_af, effect, MSIScore, expression_A)]
      if (!is.null(zinputs$rnai)) out$rnai <- tryCatch({
        r <- make_zpair(p$A_entrez, p$B_entrez, "rnai")
        c(list(rnai_ok = TRUE), zfit(r), z2_position(r, zcfg$boot))
      }, error = function(e) list(rnai_ok = FALSE, rnai_error = conditionMessage(e)))
    }
    out
  }, error = function(e) list(pair_id = p$pair_id, ok = FALSE, error = conditionMessage(e)))
  saveRDS(res, out_file)
  invisible(out_file)
}

# RNAi inputs (from the RNAi validation) with zygosity attached, if available
if (is.null(zinputs$rnai) && file.exists(zcfg$rnai_inputs)) {
  ri <- readRDS(zcfg$rnai_inputs)
  ri$a_zyg <- add_zyg(ri$a_feat, zinputs$zyg)
  zinputs$rnai <- ri
}

todo <- seq_len(nrow(inputs$pairs))
t0 <- Sys.time()
message("Zygosity: running ", length(todo), " pairs on ", bcfg$n_cores, " cores ...")
if (bcfg$n_cores > 1L && .Platform$OS.type == "unix") {
  invisible(parallel::mclapply(todo, run_zpair, mc.cores = bcfg$n_cores, mc.preschedule = FALSE))
} else invisible(lapply(todo, run_zpair))
message("Zygosity pairs done in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min")
