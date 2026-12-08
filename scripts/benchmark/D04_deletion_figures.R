# deletion-aware benchmark: figures
suppressPackageStartupMessages(library(ggplot2))
if (!exists("dcfg")) source("scripts/benchmark/D00_config.R")
if (!exists("tab")) tab <- fread(file.path(dcfg$table_dir, "D03_pair_results.csv"))
if (!exists("meta")) meta <- fread(file.path(dcfg$table_dir, "D03_meta_gains.csv"))
labs_ <- c(G_mut = "mutation 0/1/2\n(K->M)", G_deletion = "+ deletions as loss\n(M->L3)",
           G_HD_separate = "HD as own level\n(L3->L4)", G_paralog_expr = "expression B\n(L3->E)")
accent <- "#2f6db5"; grey <- "grey55"

sig <- tab[signal == TRUE & chrY_like == FALSE]
ctl <- tab[type == "control" & A_entrez %in% sig$A_entrez]
long <- melt(rbind(sig, ctl, fill = TRUE), id.vars = c("pair_id", "type"), measure.vars = names(labs_), variable.name = "gain")
long[, group := ifelse(type == "paralog", "signal paralog pairs (no chrY)", "controls, same genes A")]
ms <- meta[set %in% c("signal_noY", "controls_same_A_noY")]
ms[, group := ifelse(set == "signal_noY", "signal paralog pairs (no chrY)", "controls, same genes A")]
g1 <- ggplot(long, aes(factor(gain, names(labs_)), value, colour = group)) +
  geom_hline(yintercept = 0, colour = "grey30") +
  geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.6), alpha = 0.6, size = 1.2) +
  geom_pointrange(data = ms, aes(x = factor(gain, names(labs_)), y = median, ymin = lo, ymax = hi, group = group, shape = group),
                  position = position_dodge(width = 0.6), size = 0.4, inherit.aes = FALSE, colour = "black") +
  scale_shape_manual(values = c(1, 16), guide = "none") +
  scale_colour_manual(values = c(grey, accent)) + scale_x_discrete(labels = labs_) +
  labs(x = NULL, y = "RMSE gain on altered lines (gene effect units)", colour = NULL,
       title = "Counting homozygous deletions as loss of gene A",
       subtitle = "dots: pairs; black: median with 95% cluster-bootstrap CI over genes A") +
  theme_minimal(base_size = 11) + theme(legend.position = "top")
ggsave(file.path(dcfg$figure_dir, "D_Figure_1_gains.png"), g1, width = 9, height = 5.5, dpi = 200)

both <- tab[signal == TRUE & is.finite(est_cat4HD) & is.finite(est_cat4complete_mut) & n_HD >= 3 & n_complete_mut >= 3]
if (nrow(both)) {
  g2 <- ggplot(both, aes(est_cat4complete_mut, est_cat4HD, label = paste(A, "->", B))) +
    geom_abline(slope = 1, intercept = 0, colour = grey, linetype = 2) +
    geom_hline(yintercept = 0, colour = "grey80") + geom_vline(xintercept = 0, colour = "grey80") +
    geom_errorbar(aes(ymin = est_cat4HD - 1.96 * se_cat4HD, ymax = est_cat4HD + 1.96 * se_cat4HD), colour = grey, width = 0) +
    geom_errorbarh(aes(xmin = est_cat4complete_mut - 1.96 * se_cat4complete_mut, xmax = est_cat4complete_mut + 1.96 * se_cat4complete_mut),
                   colour = grey, height = 0) +
    geom_point(colour = accent) + geom_text(size = 3, vjust = -0.8) +
    labs(x = "beta complete mutation (status 2) vs intact", y = "beta homozygous deletion vs intact",
         title = "Is a deletion the same as a complete-loss mutation?",
         subtitle = "signal pairs with >= 3 lines in both groups; dashed line: equal effects") +
    theme_minimal(base_size = 11)
  ggsave(file.path(dcfg$figure_dir, "D_Figure_2_HD_vs_mutation.png"), g2, width = 7, height = 5.5, dpi = 200)
}
message("Deletion figures written")
