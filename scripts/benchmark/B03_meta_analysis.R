# collect per-pair results, per-pair bootstrap, and the cross-pair meta-analysis

if (!exists("inputs")) inputs <- readRDS(file.path(bcfg$cache_dir, "inputs.rds"))
files <- list.files(file.path(bcfg$cache_dir, "pairs"), full.names = TRUE)
res <- lapply(files, readRDS)
ok <- vapply(res, `[[`, logical(1), "ok")
failed <- rbindlist(lapply(res[!ok], function(r) data.table(pair_id = r$pair_id, error = r$error)))
if (nrow(failed)) bsave(failed, "B02_failed_pairs.csv")
res <- res[ok]
P <- copy(inputs$pairs)

# per-pair table: sizes, association, RMSE, R2 and gains
tab <- rbindlist(lapply(res, function(r) {
  x <- cbind(data.table(pair_id = r$pair_id), r$info, r$assoc)
  rm_ <- r$rmse_mut; names(rm_) <- paste0("rmse_mut_", names(rm_))
  ra <- r$rmse_all; names(ra) <- paste0("rmse_all_", names(ra))
  r2 <- r$r2_mut; names(r2) <- paste0("r2_mut_", names(r2))
  cbind(x, as.data.table(rm_), as.data.table(ra), as.data.table(r2))
}), fill = TRUE)
tab <- merge(P, tab, by = "pair_id")
for (k in seq_len(nrow(ladder_steps))) {
  s <- ladder_steps[k]
  set(tab, j = s$gain, value = tab[[paste0("rmse_mut_", s$from)]] - tab[[paste0("rmse_mut_", s$to)]])
  set(tab, j = paste0(s$gain, "_all"), value = tab[[paste0("rmse_all_", s$from)]] - tab[[paste0("rmse_all_", s$to)]])
}
tab[, q_binary := NA_real_]
tab[type == "paralog", q_binary := p.adjust(p_binary, "BH")]
tab[type == "control", q_binary := p.adjust(p_binary, "BH")]
tab[, signal := type == "paralog" & q_binary < 0.05 & est_binary < 0]
tab[, best_r2_mut := pmax(r2_mut_B, r2_mut_C, r2_mut_D, r2_mut_E, r2_mut_F)]

# per-pair patient bootstrap of each gain on mutant lines
set.seed(bcfg$seed)
boot_ci <- rbindlist(lapply(res, function(r) {
  m <- r$se_mut
  pat <- unique(m$PatientID); idx <- split(seq_len(nrow(m)), m$PatientID)[pat]
  mats <- as.matrix(m[, names(ladder_formulas), with = FALSE])
  draws <- replicate(bcfg$pair_boot, {
    ii <- unlist(idx[sample.int(length(pat), length(pat), TRUE)], use.names = FALSE)
    sqrt(colMeans(mats[ii, , drop = FALSE]))
  })
  rbindlist(lapply(seq_len(nrow(ladder_steps)), function(k) {
    g <- draws[ladder_steps$from[k], ] - draws[ladder_steps$to[k], ]
    data.table(pair_id = r$pair_id, gain = ladder_steps$gain[k],
               lo = quantile(g, 0.025), hi = quantile(g, 0.975))
  }))
}))
bsave(tab, "B03_pair_results.csv")
bsave(boot_ci, "B03_pair_gain_intervals.csv")

# cluster bootstrap over gene A for a statistic of a pair subset
cluster_boot <- function(x, stat, reps = bcfg$meta_boot) {
  genes <- unique(x$A_entrez); by_g <- split(seq_len(nrow(x)), x$A_entrez)[genes]
  est <- stat(x)
  draws <- replicate(reps, {
    ii <- unlist(by_g[sample.int(length(genes), length(genes), TRUE)], use.names = FALSE)
    stat(x[ii])
  })
  c(estimate = est, lo = unname(quantile(draws, 0.025, na.rm = TRUE)),
    hi = unname(quantile(draws, 0.975, na.rm = TRUE)), n_pairs = nrow(x), n_genes_A = length(genes))
}

set.seed(bcfg$seed + 1L)
gains <- ladder_steps$gain
sets <- list(
  signal_paralogs = tab[signal == TRUE],
  all_paralogs = tab[type == "paralog"],
  controls_same_A_as_signal = tab[type == "control" & A_entrez %in% tab[signal == TRUE, A_entrez]],
  all_controls = tab[type == "control"]
)
meta <- rbindlist(lapply(names(sets), function(s) rbindlist(lapply(gains, function(g) {
  x <- sets[[s]][is.finite(get(g))]
  if (nrow(x) < 2L) return(NULL)
  ans <- cluster_boot(x, function(z) median(z[[g]]))
  frac <- mean(boot_ci[gain == g & pair_id %in% x$pair_id, lo > 0])
  data.table(set = s, gain = g, median = ans[["estimate"]], lo = ans[["lo"]], hi = ans[["hi"]],
             n_pairs = ans[["n_pairs"]], n_genes_A = ans[["n_genes_A"]], frac_pairs_ci_above_0 = frac)
}))))
bsave(meta, "B03_meta_gains.csv")

# H4: signal paralog pairs vs controls of the same genes A (difference of medians)
set.seed(bcfg$seed + 2L)
contrast <- rbindlist(lapply(gains, function(g) {
  x <- rbind(sets$signal_paralogs, sets$controls_same_A_as_signal)[is.finite(get(g))]
  ans <- cluster_boot(x, function(z) median(z[type == "paralog"][[g]]) - median(z[type == "control"][[g]]))
  data.table(gain = g, diff_median_paralog_minus_control = ans[["estimate"]], lo = ans[["lo"]], hi = ans[["hi"]])
}))
bsave(contrast, "B03_paralog_vs_control.csv")

# R2 among mutants along the ladder
r2 <- rbindlist(lapply(names(sets), function(s) {
  x <- sets[[s]]
  data.table(set = s, model = names(ladder_formulas),
             median_r2_mut = sapply(names(ladder_formulas), function(m) median(x[[paste0("r2_mut_", m)]], na.rm = TRUE)))
}))
bsave(r2, "B03_r2_ladder.csv")

# secondary: gains vs pair features among all paralog pairs
pp <- tab[type == "paralog"]
feat_assoc <- rbindlist(lapply(c("G_category", "G_paralog_expr", "G_variant"), function(g) rbind(
  data.table(gain = g, feature = "min_sequence_identity", stat = "spearman_rho",
             value = cor(pp[[g]], pp$min_sequence_identity, method = "spearman", use = "complete.obs")),
  rbindlist(lapply(c("closest", "WGD", "in_same_complex"), function(f) data.table(
    gain = g, feature = f, stat = "median_TRUE_minus_FALSE",
    value = median(pp[get(f) == TRUE][[g]], na.rm = TRUE) - median(pp[get(f) == FALSE][[g]], na.rm = TRUE)))),
  data.table(gain = g, feature = "screen_SL", stat = "median_SL_minus_notSL",
             value = median(pp[screen_SL == "SL"][[g]], na.rm = TRUE) - median(pp[screen_SL == "not_SL"][[g]], na.rm = TRUE))
)))
bsave(feat_assoc, "B03_gain_vs_pair_features.csv")

# primary hypotheses
pick1 <- function(x) if (length(x)) x[1] else NA_real_
mg <- function(g, col) pick1(meta[set == "signal_paralogs" & gain == g][[col]])
cg <- function(g, col) pick1(contrast[gain == g][[col]])
hyp <- data.table(
  hypothesis = c("H1 median G_category > 0", "H2 G_variant practically zero (upper bound < margin)",
                 "H3 median G_paralog_expr > 0", "H4a G_category paralog > control",
                 "H4b G_paralog_expr paralog > control"),
  estimate = c(mg("G_category", "median"), mg("G_variant", "median"), mg("G_paralog_expr", "median"),
               cg("G_category", "diff_median_paralog_minus_control"), cg("G_paralog_expr", "diff_median_paralog_minus_control")),
  lo = c(mg("G_category", "lo"), mg("G_variant", "lo"), mg("G_paralog_expr", "lo"), cg("G_category", "lo"), cg("G_paralog_expr", "lo")),
  hi = c(mg("G_category", "hi"), mg("G_variant", "hi"), mg("G_paralog_expr", "hi"), cg("G_category", "hi"), cg("G_paralog_expr", "hi"))
)
hyp[, supported := c(lo[1] > 0, hi[2] < bcfg$equivalence_margin, lo[3] > 0, lo[4] > 0, lo[5] > 0)]
bsave(hyp, "B03_primary_hypotheses.csv")
print(hyp)
message("Signal pairs: ", nrow(sets$signal_paralogs), " of ", nrow(sets$all_paralogs), " paralog pairs")
