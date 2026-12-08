# RNAi validation: collect pairs, pre-specified tests R1-R5, gains, CRISPR vs RNAi comparison
if (!exists("rcfg")) source("scripts/benchmark/R00_config.R")
if (!exists("rinputs")) rinputs <- readRDS(file.path(rcfg$cache_dir, "inputs.rds"))
res <- lapply(list.files(file.path(rcfg$cache_dir, "pairs"), full.names = TRUE), readRDS)
ok <- vapply(res, `[[`, logical(1), "ok")
skipped <- rbindlist(lapply(res[!ok], function(r) data.table(pair_id = r$pair_id, reason = r$error)))
rsave(if (nrow(skipped)) skipped else data.table(pair_id = character(), reason = character()), "R02_skipped_pairs.csv")
res <- res[ok]

tab <- rbindlist(lapply(res, function(r) {
  x <- cbind(data.table(pair_id = r$pair_id, cv = r$cv), r$info, r$assoc)
  if (r$cv) {
    rm_ <- r$rmse_mut; names(rm_) <- paste0("rmse_mut_", names(rm_))
    r2 <- r$r2_mut; names(r2) <- paste0("r2_mut_", names(r2))
    x <- cbind(x, as.data.table(rm_), as.data.table(r2))
  }
  x
}), fill = TRUE)
tab <- merge(rinputs$pairs, tab, by = "pair_id")
for (k in seq_len(nrow(rsteps))) {
  s <- rsteps[k]
  if (paste0("rmse_mut_", s$to) %in% names(tab)) {
    set(tab, j = s$gain, value = tab[[paste0("rmse_mut_", s$from)]] - tab[[paste0("rmse_mut_", s$to)]])
    set(tab, j = paste0(s$gain, "_rel"), value = tab[[s$gain]] / tab$sd_mut)
  }
}
tab[, crispr_signal := as.logical(crispr_signal)]
tab[, group := fcase(type == "paralog" & crispr_signal %in% TRUE, "CRISPR signal pair",
                     type == "paralog", "other paralog pair",
                     type == "control", "random control",
                     default = "secondary candidate")]

# R1: replication of the 5 CRISPR signal pairs (one-sided, Holm over the signal pairs)
tab[group == "CRISPR signal pair", p1_binary_holm := p.adjust(p1_binary, "holm")]
tab[, replicated := group == "CRISPR signal pair" & p1_binary_holm < 0.05]
# R3: category ordering
tab[, s2_below_s1 := est_status_factor2 < est_status_factor1]
# exploratory discovery in RNAi alone (two-sided BH among analysed paralog pairs)
tab[type == "paralog", q_binary_rnai := p.adjust(p_binary, "BH")]

# per-pair patient bootstrap of the gains
set.seed(rcfg$seed)
boot_ci <- rbindlist(lapply(Filter(function(r) r$cv, res), function(r) {
  m <- r$se_mut; pat <- unique(m$PatientID); idx <- split(seq_len(nrow(m)), m$PatientID)[pat]
  mats <- as.matrix(m[, names(rladder), with = FALSE])
  draws <- replicate(bcfg$pair_boot, {
    ii <- unlist(idx[sample.int(length(pat), length(pat), TRUE)], use.names = FALSE)
    sqrt(colMeans(mats[ii, , drop = FALSE]))
  })
  rbindlist(lapply(seq_len(nrow(rsteps)), function(k) {
    g <- draws[rsteps$from[k], ] - draws[rsteps$to[k], ]
    data.table(pair_id = r$pair_id, gain = rsteps$gain[k], lo = quantile(g, 0.025), hi = quantile(g, 0.975))
  }))
}))
rsave(boot_ci, "R03_pair_gain_intervals.csv")

cluster_boot <- function(x, stat, reps = bcfg$meta_boot) {
  genes <- unique(x$A_entrez); by_g <- split(seq_len(nrow(x)), x$A_entrez)[genes]
  est <- stat(x)
  draws <- replicate(reps, stat(x[unlist(by_g[sample.int(length(genes), length(genes), TRUE)], use.names = FALSE)]))
  c(estimate = est, lo = unname(quantile(draws, 0.025, na.rm = TRUE)), hi = unname(quantile(draws, 0.975, na.rm = TRUE)),
    n_pairs = nrow(x), n_genes_A = length(genes))
}
set.seed(rcfg$seed + 1L)
sig_A <- tab[group == "CRISPR signal pair", A_entrez]
sets <- list(crispr_signal_pairs = tab[group == "CRISPR signal pair"],
             other_paralog_pairs = tab[group == "other paralog pair"],
             controls_same_A_as_signal = tab[group == "random control" & A_entrez %in% sig_A],
             all_controls = tab[group == "random control"])
meta <- rbindlist(lapply(names(sets), function(s) rbindlist(lapply(c(rsteps$gain, paste0(rsteps$gain, "_rel")), function(g) {
  if (!g %in% names(sets[[s]])) return(NULL)
  x <- sets[[s]][is.finite(get(g))]
  if (nrow(x) < 2L) return(NULL)
  a <- cluster_boot(x, function(z) median(z[[g]]))
  data.table(set = s, gain = g, median = a[["estimate"]], lo = a[["lo"]], hi = a[["hi"]],
             n_pairs = a[["n_pairs"]], n_genes_A = a[["n_genes_A"]])
}))))
rsave(meta, "R03_meta_gains.csv")

# R2: calibration of the one-sided test
calib <- tab[, .(n_pairs = .N, frac_p1_below_005 = mean(p1_binary < 0.05),
                 n_p1_below_005 = sum(p1_binary < 0.05), median_r_crispr_rnai = median(r_crispr_rnai, na.rm = TRUE)),
             by = group][order(group)]
rsave(calib, "R03_calibration.csv")

# primary readout
sp <- tab[group == "CRISPR signal pair"]
n_tested_signal <- nrow(sp)
verdict <- data.table(
  item = c("R1 signal pairs analysed in RNAi", "R1 signal pairs replicated (Holm one-sided p < 0.05)",
           "R2 controls with one-sided p < 0.05", "R3 signal pairs with beta(status 2) < beta(status 1)",
           "R3 signal pairs with one-sided p(diff) < 0.05",
           "Reading: dependency replicates (>= 3 of 5 and controls <= 10%)",
           "Reading: category ordering replicates (>= 4 of 5)"),
  value = c(n_tested_signal, sum(sp$replicated, na.rm = TRUE),
            sprintf("%d of %d (%.1f%%)", sum(tab[group == "random control", p1_binary] < 0.05),
                    nrow(tab[group == "random control"]), 100 * mean(tab[group == "random control", p1_binary] < 0.05)),
            sum(sp$s2_below_s1, na.rm = TRUE), sum(sp$p1_diff_s2_s1 < 0.05, na.rm = TRUE),
            sum(sp$replicated, na.rm = TRUE) >= 3 && mean(tab[group == "random control", p1_binary] < 0.05) <= 0.10,
            sum(sp$s2_below_s1, na.rm = TRUE) >= 4))
rsave(verdict, "R03_primary_readout.csv")

# side-by-side table for the signal and secondary pairs
side <- tab[group %in% c("CRISPR signal pair", "secondary candidate") | (type == "paralog" & q_binary_rnai < 0.05),
            .(pair = paste(A, "->", B), group, n, n1, n2, n_mut_no_crispr, r_crispr_rnai,
              crispr_est_binary, rnai_est_binary = est_binary, p1_binary, p1_binary_holm, replicated,
              crispr_est_s1, crispr_est_s2, rnai_est_s1 = est_status_factor1, rnai_est_s2 = est_status_factor2,
              p1_diff_s2_s1, crispr_G_category, rnai_G_category = if ("G_category" %in% names(tab)) G_category else NA_real_,
              rnai_G_category_rel = if ("G_category_rel" %in% names(tab)) G_category_rel else NA_real_,
              rnai_G_paralog_expr = if ("G_paralog_expr" %in% names(tab)) G_paralog_expr else NA_real_,
              rnai_r2_best = if ("r2_mut_E" %in% names(tab)) pmax(r2_mut_B, r2_mut_E) else NA_real_,
              indep_n_mut, indep_est_binary, indep_p1_binary, q_binary_rnai)][order(group, pair)]
rsave(side, "R03_signal_and_candidates.csv")
rsave(tab, "R03_pair_results.csv")
print(verdict)
print(side[, .(pair, n1, n2, crispr_est_binary, rnai_est_binary, p1_binary_holm, rnai_est_s1, rnai_est_s2)])
