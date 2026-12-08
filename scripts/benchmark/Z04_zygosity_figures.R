# zygosity figures
suppressPackageStartupMessages(library(ggplot2))
if (!exists("z1")) z1 <- fread(file.path(zcfg$table_dir, "Z03_signal_pairs_zygosity.csv"))
lv <- c(mono = "mono (het, subclonal, cis)", possible_bi = "possible bi (>= 2 unphased)", bi = "bi (hom AF >= 0.9, trans)")
long <- rbindlist(lapply(c("crispr", "rnai"), function(src) {
  pre <- if (src == "crispr") "" else "rnai_"
  rbindlist(lapply(names(lv), function(l) {
    e <- paste0(pre, "est_", l); n <- paste0(pre, "n_", l)
    if (!e %in% names(z1)) return(NULL)
    se_col <- paste0("se_", l)   # per-level SE kept for CRISPR only
    data.table(pair = paste(z1$A, "->", z1$B), tech = toupper(src), level = lv[[l]], est = z1[[e]], n = z1[[n]])
  }))
}))
long <- long[is.finite(est)]
long[, level := factor(level, levels = unname(lv))]
p1 <- ggplot(long, aes(est, pair, colour = level)) +
  geom_vline(xintercept = 0, colour = "grey40") +
  geom_line(aes(group = pair), colour = "grey75") +
  geom_point(size = 2.6) +
  geom_text(aes(label = n), size = 2.6, vjust = -1, show.legend = FALSE) +
  facet_wrap(~ tech, scales = "free_x") +
  scale_colour_manual(values = c("#b9cbe6", "#6f93c9", "#1f4e8c")) +
  labs(x = "difference in effect of B vs wild-type lines (own units per technology); numbers: lines", y = NULL,
       colour = NULL, title = "Dependency on the paralog by zygosity of gene-A loss",
       subtitle = "effect ~ zygosity + expression_A + lineage; levels with < 3 lines not estimated") +
  theme_minimal(base_size = 11) + theme(legend.position = "top")
ggsave(file.path(zcfg$figure_dir, "Z_Figure_1_zygosity_effects.png"), p1, width = 9, height = 4.8, dpi = 200)

if (!exists("ax")) ax <- NULL
if (!is.null(ax)) {
  ax[, zclass := factor(zclass, levels = c("wt", "subclonal", "het", "multi_cis", "multi_unphased", "trans", "hom"))]
  p2 <- ggplot(ax[!is.na(zclass)], aes(zclass, expr_z)) +
    geom_hline(yintercept = 0, colour = "grey40") +
    geom_boxplot(outlier.size = 0.5, fill = "grey92") +
    facet_wrap(~ inputs$symbols$symbol[match(A_entrez, inputs$symbols$entrez)], nrow = 2) +
    labs(x = NULL, y = "expression of A (z-score vs wild-type lines)",
         title = "Expression of gene A by zygosity class", subtitle = "lower expression in truncated alleles is consistent with NMD") +
    theme_minimal(base_size = 10) + theme(axis.text.x = element_text(angle = 35, hjust = 1))
  ggsave(file.path(zcfg$figure_dir, "Z_Figure_2_expression_by_class.png"), p2, width = 9, height = 5.5, dpi = 200)
}
