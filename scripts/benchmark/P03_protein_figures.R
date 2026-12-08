# protein of gene A: protein z by zygosity class, per gene and dataset
suppressPackageStartupMessages(library(ggplot2))
pd <- rbindlist(lapply(unique(prot$dataset), function(ds) rbindlist(lapply(genes, function(g) {
  d <- gene_table(g, ds)[is.finite(protein_z)]
  if (!nrow(d)) return(NULL)
  d[, .(dataset = ds, A = sym(g), zclass, protein_z)]
}))))
pd[, zclass := factor(zclass, levels = c("wt", "subclonal", "het", "multi_cis", "multi_unphased", "trans", "hom"))]
pd <- pd[!is.na(zclass)]
cnt <- pd[, .N, by = .(dataset, A, zclass)]
p <- ggplot(pd, aes(zclass, protein_z)) +
  geom_hline(yintercept = 0, colour = "grey40") +
  geom_boxplot(outlier.size = 0.4, fill = "grey92") +
  geom_text(data = cnt, aes(y = Inf, label = N), vjust = 1.3, size = 2.5, colour = "grey30") +
  facet_grid(dataset ~ A) +
  labs(x = NULL, y = "protein of A (z-score vs wild-type lines)",
       title = "Protein of gene A by zygosity of its loss",
       subtitle = "ProCan: DIA-MS, Gonçalves 2022; CCLE: TMT, Nusinow 2020; numbers: lines") +
  theme_minimal(base_size = 10) + theme(axis.text.x = element_text(angle = 40, hjust = 1))
ggsave(file.path(pcfg$figure_dir, "P_Figure_1_protein_by_class.png"), p, width = 11, height = 5.5, dpi = 200)
