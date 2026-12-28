# post hoc checks computed only from result tables already in results/ (no DepMap files needed)
# added on 2026-12-25 after a review of the finished analyses; nothing here was pre-specified
# Rscript scripts/benchmark/C01_checks_from_tables.R      (from the project root)
suppressPackageStartupMessages(library(data.table))

out_dir <- Sys.getenv("BENCH_CHECKS_OUT_DIR", "results/paralog_checks")
table_dir <- file.path(out_dir, "tables")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
csave <- function(x, name) fwrite(as.data.table(x), file.path(table_dir, name))
rd <- function(...) fread(file.path("results", ...))

# C1: are the per-pair differences homogeneous enough for one pooled number?
# fixed effect = the inverse-variance mean used in the pre-specified summaries;
# random effects = DerSimonian-Laird tau^2 with a Hartung-Knapp interval (t, k - 1 df; never narrower than DL)
pool_both <- function(est, se) {
  ok <- is.finite(est) & is.finite(se) & se > 0
  y <- est[ok]; s <- se[ok]; k <- length(y)
  if (k < 2L) return(data.table(k = k))
  w <- 1 / s^2
  fe <- sum(w * y) / sum(w); fe_se <- sqrt(1 / sum(w))
  Q <- sum(w * (y - fe)^2)
  tau2 <- max(0, (Q - (k - 1)) / (sum(w) - sum(w^2) / sum(w)))
  wr <- 1 / (s^2 + tau2)
  re <- sum(wr * y) / sum(wr)
  re_se <- sqrt(max(1 / sum(wr), sum(wr * (y - re)^2) / ((k - 1) * sum(wr))))
  tq <- qt(0.975, k - 1)
  data.table(k = k, min_est = min(y), max_est = max(y),
             fixed = fe, fixed_lo = fe - 1.96 * fe_se, fixed_hi = fe + 1.96 * fe_se,
             Q = Q, p_Q = pchisq(Q, k - 1, lower.tail = FALSE), I2 = max(0, (Q - (k - 1)) / Q), tau = sqrt(tau2),
             random = re, random_lo = re - tq * re_se, random_hi = re + tq * re_se)
}
z <- rd("paralog_zygosity", "tables", "Z03_signal_pairs_zygosity.csv")
p <- rd("paralog_protein", "tables", "P02_protein_by_status_and_zygosity.csv")
pooled <- function(label, est, se) cbind(data.table(analysis = label), pool_both(est, se))
het <- rbindlist(c(
  list(pooled("Z1 CRISPR, bi - mono", z$diff_bi_mono, z$se_diff_bi_mono),
       pooled("Z5a CRISPR, + MSIScore", z$msi_cov_diff, z$msi_cov_se),
       pooled("Z5b CRISPR, MSI-high excluded", z$msi_excl_diff, z$msi_excl_se),
       pooled("Z7 RNAi, bi - mono", z$rnai_diff_bi_mono, z$rnai_se_diff_bi_mono)),
  unlist(lapply(unique(p$dataset), function(ds) list(
    pooled(paste("P1", ds, "protein, status 2 - status 1"), p[dataset == ds, diff_s2_s1], p[dataset == ds, se_s2_s1]),
    pooled(paste("P2", ds, "protein, bi - mono"), p[dataset == ds, diff_bi_mono], p[dataset == ds, se_bi_mono]))),
    recursive = FALSE)), fill = TRUE)
csave(het, "C01_pooled_heterogeneity.csv")

# pairs that drop out of a pooled estimate (no estimate for that pair)
dropped <- rbind(
  z[!is.finite(msi_excl_diff), .(analysis = "Z5b CRISPR, MSI-high excluded", pair = paste(A, "->", B),
                                 n_mutant_lines = n_mono + n_possible_bi + n_bi, n_msi_high_mutant_lines = n_msi_high_mut)],
  z[!is.finite(rnai_diff_bi_mono), .(analysis = "Z7 RNAi, bi - mono", pair = paste(A, "->", B),
                                     n_mutant_lines = n_mono + n_possible_bi + n_bi, n_msi_high_mutant_lines = n_msi_high_mut)])
csave(dropped, "C01_pairs_without_estimate.csv")

# C2: calibration of the cluster-robust tests. Random controls have no expected association, so about 5% of them
# should reach nominal p < 0.05. Signal pairs are left out of the paralog rows.
runs <- c(main = "paralog_benchmark", min5 = "paralog_benchmark_min5")
calib <- rbindlist(lapply(names(runs), function(r) {
  t <- rd(runs[[r]], "tables", "B03_pair_results.csv")
  t[, group := fifelse(type == "control", "random control", fifelse(signal, "signal pair", "other paralog pair"))]
  one <- function(x, genes_A) x[group != "signal pair", .(
    run = r, genes_A = genes_A, n_pairs = .N,
    frac_p_binary_below_005 = mean(p_binary < 0.05, na.rm = TRUE),
    frac_p_status1_below_005 = mean(p_status_factor1 < 0.05, na.rm = TRUE),
    frac_p_status2_below_005 = mean(p_status_factor2 < 0.05, na.rm = TRUE),
    frac_p_status2_below_001 = mean(p_status_factor2 < 0.01, na.rm = TRUE),
    min_p_status2 = min(p_status_factor2, na.rm = TRUE)), by = group]
  # TP53 status goes with many dependencies that have nothing to do with paralogs, so it is also shown left out
  rbind(one(t, "all"), one(t[A != "TP53"], "without TP53"))
}))
csave(calib, "C02_test_calibration.csv")

# C3: the pre-specified signal rule uses the binary call. What if the rule used status 2 (BH within paralog pairs)?
alt <- rbindlist(lapply(names(runs), function(r) {
  t <- rd(runs[[r]], "tables", "B03_pair_results.csv")
  t[, q_status2 := NA_real_]
  t[type == "paralog", q_status2 := p.adjust(p_status_factor2, "BH")]
  t[type == "control", q_status2 := p.adjust(p_status_factor2, "BH")]
  t[q_status2 < 0.05, .(run = r, type, A, B, n1, n2, est_status1 = est_status_factor1, est_status2 = est_status_factor2,
                        p_status2 = p_status_factor2, q_status2, q_binary, signal_prespecified = signal, screen_SL)][
                          order(type, q_status2)]
}))
csave(alt, "C03_signal_rule_status2.csv")

print(het[, .(analysis, k, fixed = round(fixed, 3), I2 = round(I2, 2), random = round(random, 3),
              random_lo = round(random_lo, 3), random_hi = round(random_hi, 3))])
print(calib)
print(alt[, .(run, type, A, B, n1, n2, est_status2 = round(est_status2, 3), q_status2 = signif(q_status2, 2), signal_prespecified)])
