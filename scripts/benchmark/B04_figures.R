# figures for the paralog benchmark
suppressPackageStartupMessages(library(ggplot2))
if (!exists("tab")) tab <- fread(file.path(bcfg$table_dir, "B03_pair_results.csv"))
if (!exists("meta")) meta <- fread(file.path(bcfg$table_dir, "B03_meta_gains.csv"))
step_labels <- c(G_signal = "binary\n(K->A)", G_category = "0/1/2\n(A->B)", G_CN = "CN of A\n(B->C)",
                 G_variant = "VAF, LoF counts\n(C->D)", G_paralog_expr = "expression B\n(B->E)",
                 G_interaction = "mutant x expr B\n(E->F)")
grey <- "grey55"; accent <- "#2f6db5"

# gains per ladder step: signal paralog pairs vs controls of the same genes A
long <- melt(tab[signal == TRUE | (type == "control" & A_entrez %in% tab[signal == TRUE, A_entrez])],
             id.vars = c("pair_id", "type"), measure.vars = names(step_labels), variable.name = "gain")
long[, group := ifelse(type == "paralog", "paralog pairs with signal", "random controls, same genes A")]
ms <- meta[set %in% c("signal_paralogs", "controls_same_A_as_signal")]
ms[, group := ifelse(set == "signal_paralogs", "paralog pairs with signal", "random controls, same genes A")]
pd <- position_dodge(width = 0.6)
g1 <- ggplot(long, aes(factor(gain, names(step_labels)), value, colour = group)) +
  geom_hline(yintercept = 0, colour = "grey30") +
  geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.6), alpha = 0.6, size = 1.2) +
  geom_pointrange(data = ms, aes(x = factor(gain, names(step_labels)), y = median, ymin = lo, ymax = hi,
                                 group = group, shape = group),
                  position = pd, size = 0.4, inherit.aes = FALSE, colour = "black") +
  scale_shape_manual(values = c(16, 1), guide = "none") +
  scale_colour_manual(values = c(accent, grey)) +
  scale_x_discrete(labels = step_labels) +
  coord_cartesian(ylim = range(c(long$value, ms$lo, ms$hi), na.rm = TRUE)) +
  labs(x = NULL, y = "RMSE gain on mutant lines (gene effect units)", colour = NULL,
       title = "What each annotation layer adds, across paralog pairs",
       subtitle = "dots: pairs; black: median with 95% cluster-bootstrap CI over genes A") +
  theme_minimal(base_size = 11) + theme(legend.position = "top")
ggsave(file.path(bcfg$figure_dir, "B_Figure_1_gains.png"), g1, width = 9, height = 5.5, dpi = 200)

# association of category 2 with paralog dependency: paralogs vs controls
g2 <- ggplot(tab[is.finite(est_status_factor2)], aes(est_status_factor2, -log10(p_status_factor2), colour = type)) +
  geom_point(alpha = 0.5, size = 1) + geom_vline(xintercept = 0, colour = "grey30") +
  scale_colour_manual(values = c(control = grey, paralog = accent)) +
  labs(x = "beta status 2 vs 0 (gene effect of B)", y = "-log10 p (cluster-robust)", colour = NULL,
       title = "Category 2 of gene A and dependency on gene B") +
  theme_minimal(base_size = 11)
ggsave(file.path(bcfg$figure_dir, "B_Figure_2_association.png"), g2, width = 7, height = 5, dpi = 200)

# R2 among mutants along the ladder
r2 <- fread(file.path(bcfg$table_dir, "B03_r2_ladder.csv"))
g3 <- ggplot(r2[set %in% c("signal_paralogs", "controls_same_A_as_signal")],
             aes(factor(model, names(ladder_formulas)), median_r2_mut, group = set, colour = set)) +
  geom_hline(yintercept = 0, colour = "grey30") + geom_line() + geom_point() +
  scale_colour_manual(values = c(signal_paralogs = accent, controls_same_A_as_signal = grey)) +
  labs(x = "model", y = "median out-of-fold R2 among mutant lines", colour = NULL,
       title = "How much of the mutant-line variation the ladder explains") +
  theme_minimal(base_size = 11)
ggsave(file.path(bcfg$figure_dir, "B_Figure_3_r2.png"), g3, width = 7, height = 4.5, dpi = 200)
message("Figures written to ", bcfg$figure_dir)
