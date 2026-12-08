# deletion-aware benchmark: collect results and summarise across pairs
if (!exists("dcfg")) source("scripts/benchmark/D00_config.R")
if (!exists("dinputs")) dinputs <- readRDS(file.path(dcfg$cache_dir, "inputs.rds"))
if (!exists("deletion_steps")) deletion_steps <- data.table(
  gain = c("G_mut", "G_deletion", "G_HD_separate", "G_paralog_expr"),
  from = c("K", "M", "L3", "L3"), to = c("M", "L3", "L4", "E"))
mods <- c("K", "M", "L3", "L4", "E")

res <- lapply(list.files(file.path(dcfg$cache_dir, "pairs"), full.names = TRUE), readRDS)
ok <- vapply(res, `[[`, logical(1), "ok")
failed <- rbindlist(lapply(res[!ok], function(r) data.table(pair_id = r$pair_id, error = r$error)))
if (nrow(failed)) dsave(failed, "D02_failed_pairs.csv")
res <- res[ok]
names(res) <- vapply(res, `[[`, character(1), "pair_id")

tab <- rbindlist(lapply(res, function(r) {
  ra <- r$rmse_alt; names(ra) <- paste0("rmse_alt_", names(ra))
  rh <- r$rmse_hd; names(rh) <- paste0("rmse_hd_", names(rh))
  r2 <- r$r2_alt; names(r2) <- paste0("r2_alt_", names(r2))
  cbind(data.table(pair_id = r$pair_id), r$info, r$assoc, as.data.table(ra), as.data.table(rh), as.data.table(r2))
}), fill = TRUE)
tab <- merge(dinputs$pairs, tab, by = "pair_id")
for (k in seq_len(nrow(deletion_steps))) {
  s <- deletion_steps[k]
  set(tab, j = s$gain, value = tab[[paste0("rmse_alt_", s$from)]] - tab[[paste0("rmse_alt_", s$to)]])
  set(tab, j = paste0(s$gain, "_HDlines"), value = tab[[paste0("rmse_hd_", s$from)]] - tab[[paste0("rmse_hd_", s$to)]])
}
tab[, chrY_like := n_HD / n > 0.5]
tab[, q_complete := NA_real_]
tab[type == "paralog", q_complete := p.adjust(p_loss3complete, "BH")]
tab[type == "control", q_complete := p.adjust(p_loss3complete, "BH")]
tab[, signal := type == "paralog" & q_complete < 0.05 & est_loss3complete < 0]
tab[, control_signal := type == "control" & q_complete < 0.05 & est_loss3complete < 0]
# was this pair a signal pair in the mutation-only benchmark?
mo <- file.path(bcfg$out_dir, "tables", "B03_pair_results.csv")
if (file.exists(mo)) {
  m <- fread(mo, select = c("pair_id", "signal"))
  tab[, signal_mutation_only := pair_id %in% m[signal == TRUE, pair_id]]
  tab[, tested_mutation_only := pair_id %in% m$pair_id]
}
tab[, hd_share_complete := n_HD / (n_HD + n_complete_mut)]

# per-pair patient bootstrap for signal pairs and their controls
set.seed(dcfg$seed)
focus <- tab[signal == TRUE | (type == "control" & A_entrez %in% tab[signal == TRUE, A_entrez]), pair_id]
boot_ci <- rbindlist(lapply(res[focus], function(r) {
  m <- r$se_alt; mcols <- intersect(mods, names(m))
  pat <- unique(m$PatientID); idx <- split(seq_len(nrow(m)), m$PatientID)[pat]
  mats <- as.matrix(m[, mcols, with = FALSE])
  draws <- replicate(bcfg$pair_boot, {
    ii <- unlist(idx[sample.int(length(pat), length(pat), TRUE)], use.names = FALSE)
    sqrt(colMeans(mats[ii, , drop = FALSE]))
  })
  rbindlist(lapply(seq_len(nrow(deletion_steps)), function(k) {
    g <- draws[deletion_steps$from[k], ] - draws[deletion_steps$to[k], ]
    data.table(pair_id = r$pair_id, gain = deletion_steps$gain[k], lo = quantile(g, 0.025), hi = quantile(g, 0.975))
  }))
}))
dsave(tab, "D03_pair_results.csv")
dsave(boot_ci, "D03_pair_gain_intervals.csv")

cluster_boot <- function(x, stat, reps = bcfg$meta_boot) {
  genes <- unique(x$A_entrez); by_g <- split(seq_len(nrow(x)), x$A_entrez)[genes]
  draws <- replicate(reps, stat(x[unlist(by_g[sample.int(length(genes), length(genes), TRUE)], use.names = FALSE)]))
  c(estimate = stat(x), lo = unname(quantile(draws, 0.025, na.rm = TRUE)), hi = unname(quantile(draws, 0.975, na.rm = TRUE)),
    n_pairs = nrow(x), n_genes_A = length(genes))
}
sig_A <- tab[signal == TRUE, A_entrez]; sig_A_noY <- tab[signal == TRUE & !chrY_like, A_entrez]
sets <- list(
  signal_all = tab[signal == TRUE],
  signal_noY = tab[signal == TRUE & !chrY_like],
  signal_with_HD = tab[signal == TRUE & !chrY_like & n_HD >= 3],
  controls_same_A = tab[type == "control" & A_entrez %in% sig_A],
  controls_same_A_noY = tab[type == "control" & A_entrez %in% sig_A_noY],
  all_paralogs = tab[type == "paralog"]
)
set.seed(dcfg$seed + 1L)
meta <- rbindlist(lapply(names(sets), function(s) rbindlist(lapply(deletion_steps$gain, function(g) {
  x <- sets[[s]][is.finite(get(g))]
  if (nrow(x) < 2L) return(NULL)
  a <- cluster_boot(x, function(z) median(z[[g]]))
  data.table(set = s, gain = g, median = a[["estimate"]], lo = a[["lo"]], hi = a[["hi"]],
             n_pairs = a[["n_pairs"]], n_genes_A = a[["n_genes_A"]])
}))))
dsave(meta, "D03_meta_gains.csv")

counts <- data.table(
  item = c("paralog pairs analysed", "signal paralog pairs", "  of them chrY-like", "  of them with >= 3 HD lines (non-Y)",
           "  of them also signal in mutation-only run", "controls analysed", "control signals"),
  value = c(tab[type == "paralog", .N], tab[signal == TRUE, .N], tab[signal == TRUE & chrY_like, .N],
            tab[signal == TRUE & !chrY_like & n_HD >= 3, .N],
            if ("signal_mutation_only" %in% names(tab)) tab[signal == TRUE & signal_mutation_only, .N] else NA_integer_,
            tab[type == "control", .N], tab[control_signal == TRUE, .N]))
dsave(counts, "D03_counts.csv")
print(counts)
print(meta[set %in% c("signal_all", "signal_noY", "signal_with_HD", "controls_same_A_noY")])
