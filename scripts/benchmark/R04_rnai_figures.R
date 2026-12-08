# RNAi validation figures
suppressPackageStartupMessages(library(ggplot2))
if (!exists("tab")) tab <- fread(file.path(rcfg$table_dir, "R03_pair_results.csv"))
cols <- c("CRISPR signal pair" = "#2f6db5", "other paralog pair" = "grey60",
          "random control" = "grey80", "secondary candidate" = "#d07a1f")

lab_layer <- if (requireNamespace("ggrepel", quietly = TRUE)) ggrepel::geom_text_repel else
  function(...) geom_text(..., hjust = -0.1, vjust = -0.6)

# 1. binary association: CRISPR vs RNAi, every analysed pair
p1 <- ggplot(tab[order(group != "random control", group == "CRISPR signal pair")],
             aes(crispr_est_binary, est_binary, colour = group)) +
  geom_hline(yintercept = 0, colour = "grey40") + geom_vline(xintercept = 0, colour = "grey40") +
  geom_errorbar(data = tab[group %in% c("CRISPR signal pair", "secondary candidate")],
                aes(ymin = est_binary - 1.96 * se_binary, ymax = est_binary + 1.96 * se_binary), width = 0) +
  geom_point(aes(size = group == "CRISPR signal pair"), alpha = 0.8) +
  lab_layer(data = tab[group %in% c("CRISPR signal pair", "secondary candidate")],
            aes(label = paste(A, "->", B)), size = 3, show.legend = FALSE) +
  scale_colour_manual(values = cols) + scale_size_manual(values = c(1.3, 2.6), guide = "none") +
  labs(x = "CRISPR (Chronos): effect of mutated A on B", y = "RNAi (DEMETER2): effect of mutated A on B",
       colour = NULL, title = "Mutation-linked dependency, CRISPR vs RNAi",
       subtitle = "beta(binary) from effect ~ binary + expression_A + lineage; bars: 95% CI (cluster-robust)") +
  theme_minimal(base_size = 11) + theme(legend.position = "top")
ggsave(file.path(rcfg$figure_dir, "R_Figure_1_crispr_vs_rnai.png"), p1, width = 8, height = 6.5, dpi = 200)

# 2. status 1 vs status 2, signal pairs, both technologies (own scale per panel)
sp <- tab[group %in% c("CRISPR signal pair", "secondary candidate")]
long <- rbind(
  sp[, .(pair = paste(A, "->", B), tech = "CRISPR", status = "status 1", est = crispr_est_s1)],
  sp[, .(pair = paste(A, "->", B), tech = "CRISPR", status = "status 2", est = crispr_est_s2)],
  sp[, .(pair = paste(A, "->", B), tech = "RNAi", status = "status 1", est = est_status_factor1)],
  sp[, .(pair = paste(A, "->", B), tech = "RNAi", status = "status 2", est = est_status_factor2)])
long <- long[is.finite(est)]
p2 <- ggplot(long, aes(est, pair, colour = status)) +
  geom_vline(xintercept = 0, colour = "grey40") +
  geom_line(aes(group = pair), colour = "grey70") + geom_point(size = 2.5) +
  facet_wrap(~ tech, scales = "free_x") +
  scale_colour_manual(values = c("status 1" = "#9bb7dd", "status 2" = "#1f4e8c")) +
  labs(x = "difference in effect of B vs status-0 lines (own units per technology)", y = NULL, colour = NULL,
       title = "Category 0/1/2 in CRISPR and in RNAi",
       subtitle = "secondary candidates have no CRISPR estimate here") +
  theme_minimal(base_size = 11) + theme(legend.position = "top")
ggsave(file.path(rcfg$figure_dir, "R_Figure_2_categories.png"), p2, width = 8, height = 4.5, dpi = 200)
