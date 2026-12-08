# zygosity: collect pairs, Z1-Z7 summaries and pre-specified readings
if (!exists("zinputs")) zinputs <- readRDS(file.path(zcfg$cache_dir, "zinputs.rds"))
res <- lapply(list.files(file.path(zcfg$cache_dir, "pairs"), full.names = TRUE), readRDS)
ok <- vapply(res, `[[`, logical(1), "ok")
zsave(rbindlist(lapply(res[!ok], function(r) data.table(pair_id = r$pair_id, reason = r$error))), "Z02_skipped_pairs.csv")
res <- res[ok]
P <- inputs$pairs[, .(pair_id, A, B, A_entrez, type)]
sym <- function(e) inputs$symbols$symbol[match(e, inputs$symbols$entrez)]

# per-pair table: association with zygosity and RMSE of the ladder
tab <- rbindlist(lapply(res, function(r) cbind(data.table(pair_id = r$pair_id, signal = r$signal), r$assoc,
                                                as.data.table(setNames(r$rmse_mut, paste0("rmse_", names(r$rmse_mut)))))),
                 fill = TRUE)
tab <- merge(P, tab, by = "pair_id")
tab[, `:=`(G_zyg = rmse_B - rmse_Z, G_status = rmse_K - rmse_B, G_zyg_with_exprB = rmse_E - rmse_ZE)]
tab[, group := fcase(signal, "signal pair", type == "paralog", "other paralog pair", default = "random control")]

# per-pair bootstrap of G_zyg
set.seed(zcfg$seed)
gci <- rbindlist(lapply(res, function(r) {
  m <- r$se_mut; pat <- unique(m$PatientID); idx <- split(seq_len(nrow(m)), m$PatientID)[pat]
  mats <- as.matrix(m[, c("B", "Z", "E", "ZE"), with = FALSE])
  dr <- replicate(bcfg$pair_boot, { ii <- unlist(idx[sample.int(length(pat), length(pat), TRUE)], use.names = FALSE)
    sqrt(colMeans(mats[ii, , drop = FALSE])) })
  data.table(pair_id = r$pair_id, G_zyg_lo = quantile(dr["B", ] - dr["Z", ], 0.025), G_zyg_hi = quantile(dr["B", ] - dr["Z", ], 0.975))
}))
tab <- merge(tab, gci, by = "pair_id")
zsave(tab, "Z02_pair_results.csv")

cluster_boot <- function(x, stat, reps = bcfg$meta_boot) {
  genes <- unique(x$A_entrez); by_g <- split(seq_len(nrow(x)), x$A_entrez)[genes]
  draws <- replicate(reps, stat(x[unlist(by_g[sample.int(length(genes), length(genes), TRUE)], use.names = FALSE)]))
  c(est = stat(x), lo = unname(quantile(draws, 0.025, na.rm = TRUE)), hi = unname(quantile(draws, 0.975, na.rm = TRUE)))
}
set.seed(zcfg$seed + 1L)
z4 <- rbindlist(lapply(c("signal pair", "other paralog pair", "random control"), function(g) {
  x <- tab[group == g & is.finite(G_zyg)]
  if (nrow(x) < 2L) return(NULL)
  rbindlist(lapply(c("G_zyg", "G_zyg_with_exprB", "G_status"), function(s) {
    a <- cluster_boot(x, function(z) median(z[[s]]))
    data.table(group = g, gain = s, median = a[["est"]], lo = a[["lo"]], hi = a[["hi"]], n_pairs = nrow(x))
  }))
}))
zsave(z4, "Z03_prediction_gains.csv")

# Z1, Z2, Z5, Z7 for signal pairs
sig <- Filter(function(r) r$signal, res)
ivw <- function(est, se) { w <- 1 / se^2; ok <- is.finite(est) & is.finite(w)
  m <- sum(w[ok] * est[ok]) / sum(w[ok]); s <- sqrt(1 / sum(w[ok])); c(est = m, lo = m - 1.96 * s, hi = m + 1.96 * s) }
z1 <- rbindlist(lapply(sig, function(r) {
  a <- r$assoc; m1 <- r$msi_cov; m2 <- r$msi_excl
  row <- data.table(pair_id = r$pair_id)
  for (nm in c("n_mono", "n_possible_bi", "n_bi", "est_mono", "est_possible_bi", "est_bi", "diff_bi_mono", "se_diff_bi_mono", "p1_diff_bi_mono"))
    set(row, j = nm, value = if (!is.null(a[[nm]])) a[[nm]] else NA_real_)
  row[, `:=`(pos_possible_bi = r$z2$pos_possible_bi, pos_lo = r$z2$pos_lo, pos_hi = r$z2$pos_hi,
             msi_cov_diff = if (!is.null(m1$diff_bi_mono)) m1$diff_bi_mono else NA_real_,
             msi_cov_se = if (!is.null(m1$se_diff_bi_mono)) m1$se_diff_bi_mono else NA_real_,
             msi_excl_diff = if (!is.null(m2$diff_bi_mono)) m2$diff_bi_mono else NA_real_,
             msi_excl_se = if (!is.null(m2$se_diff_bi_mono)) m2$se_diff_bi_mono else NA_real_,
             n_msi_high_mut = r$n_msi_high_mut)]
  if (!is.null(r$rnai) && isTRUE(r$rnai$rnai_ok)) {
    for (nm in c("n_mono", "n_possible_bi", "n_bi", "est_mono", "est_possible_bi", "est_bi", "diff_bi_mono", "se_diff_bi_mono", "p1_diff_bi_mono", "pos_possible_bi", "pos_lo", "pos_hi"))
      set(row, j = paste0("rnai_", nm), value = if (!is.null(r$rnai[[nm]])) r$rnai[[nm]] else NA_real_)
  }
  row
}), fill = TRUE)
z1 <- merge(P[, .(pair_id, A, B, A_entrez)], z1, by = "pair_id")
zsave(z1, "Z03_signal_pairs_zygosity.csv")

pool <- rbind(
  data.table(analysis = "Z1 CRISPR, bi - mono", t(ivw(z1$diff_bi_mono, z1$se_diff_bi_mono))),
  data.table(analysis = "Z5a CRISPR, + MSIScore", t(ivw(z1$msi_cov_diff, z1$msi_cov_se))),
  data.table(analysis = "Z5b CRISPR, MSI-high excluded", t(ivw(z1$msi_excl_diff, z1$msi_excl_se))),
  if ("rnai_diff_bi_mono" %in% names(z1)) data.table(analysis = "Z7 RNAi, bi - mono", t(ivw(z1$rnai_diff_bi_mono, z1$rnai_se_diff_bi_mono))))
zsave(pool, "Z03_pooled_bi_minus_mono.csv")

# Z3: lines whose DepMap status disagrees with the genotype-based class (signal pairs)
lines <- rbindlist(lapply(sig, function(r) {
  l <- copy(r$lines); l[, pair_id := r$pair_id]
  l[, `:=`(pair_mean_s1 = mean(effect[status == 1]), pair_mean_s2 = mean(effect[status == 2]))]
  l
}))
z3 <- lines[(status == 1 & zyg == "bi") | (status == 2 & zclass == "multi_cis")]
zsave(merge(P[, .(pair_id, A, B)], z3, by = "pair_id"), "Z03_discordant_lines.csv")

# Z6: expression and CN of A by zygosity class (6 genes A of signal and near-signal pairs), within-gene z-scores
z6_genes <- unique(c(z1$A_entrez, inputs$pairs[A == "CREBBP", A_entrez]))
ax <- zinputs$a_zyg[A_entrez %in% z6_genes]
ax[, `:=`(expr_z = (expression_A - mean(expression_A[zyg == "wt"])) / sd(expression_A[zyg == "wt"])), by = A_entrez]
z6 <- ax[, .(n = .N, mean_expr_z = mean(expr_z), median_cn = median(copy_number_A),
             frac_cn_below_0.75 = mean(copy_number_A < 0.75)), by = .(A = sym(A_entrez), zclass)][order(A, zclass)]
z6_pooled <- ax[, .(n = .N, mean_expr_z = mean(expr_z), median_cn = median(copy_number_A),
                    frac_cn_below_0.75 = mean(copy_number_A < 0.75)), by = zclass][order(zclass)]
zsave(z6, "Z03_expression_cn_by_class.csv"); zsave(z6_pooled, "Z03_expression_cn_by_class_pooled.csv")

# pre-specified readings
p_z1 <- pool[analysis == "Z1 CRISPR, bi - mono"]
g_sig <- z4[group == "signal pair" & gain == "G_zyg"]
reading <- data.table(
  item = c("Signal pairs analysed", "Pairs with beta(bi) < beta(mono), one-sided p < 0.05",
           "Pooled bi - mono (CRISPR), 95% CI", "Reading: dependency follows biallelic loss (>= 4 of 5 and pooled CI < 0)",
           "Median G_zyg over signal pairs, 95% cluster CI", "Reading: zygosity predicts better than DepMap status",
           "Z5a pooled with MSIScore covariate", "Z5b pooled without MSI-high lines", "Z5 conclusion holds"),
  value = c(nrow(z1), sum(z1$p1_diff_bi_mono < 0.05, na.rm = TRUE),
            sprintf("%.3f [%.3f, %.3f]", p_z1$est, p_z1$lo, p_z1$hi),
            sum(z1$p1_diff_bi_mono < 0.05, na.rm = TRUE) >= 4 && p_z1$hi < 0,
            sprintf("%.4f [%.4f, %.4f]", g_sig$median, g_sig$lo, g_sig$hi), g_sig$lo > 0,
            sprintf("%.3f [%.3f, %.3f]", pool[2]$est, pool[2]$lo, pool[2]$hi),
            sprintf("%.3f [%.3f, %.3f]", pool[3]$est, pool[3]$lo, pool[3]$hi),
            pool[2]$hi < 0 && pool[3]$hi < 0))
zsave(reading, "Z03_readings.csv")
print(reading); print(z1[, .(A, B, n_mono, n_possible_bi, n_bi, est_mono, est_possible_bi, est_bi, p1_diff_bi_mono, pos_possible_bi)])
