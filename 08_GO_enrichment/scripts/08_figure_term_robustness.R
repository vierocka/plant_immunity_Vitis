#!/usr/bin/env Rscript
###############################################################################
# 08_GO_enrichment / 08_figure_term_robustness.R   (2026-12-08)
# How many significant terms survive removal of their 1 or 2 strongest genes (outputs of 07)?
#  A  ORA (GO BP, three sources pooled; classic FDR < 0.05): % still FDR < 0.05 after removing 1 / 2 DE genes
#     (EASE-type jackknife, Hosack et al. 2003), by number of DE genes in the term.
#  B  same terms: % supported by >= 3 distinct homologs / STRING proteins (paralogs of one homolog counted once).
#  C  GSEA (all collections; padj < 0.05): % still FDR < 0.05 with the same sign after removing the 1 / 2 leading-edge
#     genes with the largest |Wald z|, by original FDR.
# Output: results/robustness/Figure_term_robustness.{pdf,png} + source table
###############################################################################
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
d <- "08_GO_enrichment/results/robustness"
c1 <- "#257de0"; c2 <- "#f47230"; col_txt <- "#191919"; col_sub <- "#666666"; col_grid <- "#e6e6e6"
th <- theme_minimal(base_size = 9) + theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
  panel.grid.major.y = element_line(colour = col_grid, linewidth = 0.3), axis.text = element_text(colour = col_sub),
  plot.title = element_text(face = "bold", size = 10), plot.subtitle = element_text(colour = col_sub, size = 8),
  legend.position = "top", legend.title = element_blank(), legend.justification = "left")

o <- fread(file.path(d, "ORA_significant_terms_robustness.tsv"))
o[, bin := cut(n_DE, c(0, 5, 10, 20, 50, Inf), labels = c("3-5", "6-10", "11-20", "21-50", ">50"))]
a <- o[, .(n = .N, `remove 1 gene` = 100 * mean(FDR_j1 < 0.05), `remove 2 genes` = 100 * mean(FDR_j2 < 0.05),
           units3 = 100 * mean(n_units >= 3)), by = bin][order(bin)]
la <- melt(a, id.vars = c("bin", "n"), measure.vars = c("remove 1 gene", "remove 2 genes"))
pA <- ggplot(la, aes(bin, value, fill = variable)) + geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  geom_text(aes(label = round(value)), position = position_dodge(width = 0.8), vjust = -0.3, size = 2.4, colour = col_txt) +
  geom_text(data = a, aes(bin, -6, label = paste0("n=", n)), inherit.aes = FALSE, size = 2.3, colour = col_sub) +
  scale_fill_manual(values = c(c1, c2)) + scale_y_continuous(limits = c(-9, 105), breaks = seq(0, 100, 25)) +
  labs(title = "A  ORA: remove genes", subtitle = "GO BP, 3 sources\n% still FDR < 0.05",
       x = "DE genes in term", y = "% of significant terms") + th
pB <- ggplot(a, aes(bin, units3)) + geom_col(fill = c1, width = 0.6) +
  geom_text(aes(label = round(units3)), vjust = -0.3, size = 2.4, colour = col_txt) + scale_y_continuous(limits = c(0, 105), breaks = seq(0, 100, 25)) +
  labs(title = "B  ORA: distinct homologs", subtitle = "% of terms with >= 3 distinct\nhomologs or proteins",
       x = "DE genes in term", y = "% of significant terms") + th
g <- fread(file.path(d, "GSEA_term_robustness.tsv"))
g[, bin := cut(padj, c(0, 1e-3, 1e-2, 0.05), labels = c("< 0.001", "0.001-0.01", "0.01-0.05"))]
b <- g[, .(n = .N, `remove 1 gene` = 100 * mean(FDR_drop1 < 0.05 & sign(NES_drop1) == sign(NES)),
           `remove 2 genes` = 100 * mean(FDR_drop2 < 0.05 & sign(NES_drop2) == sign(NES))), by = bin][order(bin)]
lb <- melt(b, id.vars = c("bin", "n"))
pC <- ggplot(lb, aes(bin, value, fill = variable)) + geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  geom_text(aes(label = round(value)), position = position_dodge(width = 0.8), vjust = -0.3, size = 2.4, colour = col_txt) +
  geom_text(data = b, aes(bin, -6, label = paste0("n=", n)), inherit.aes = FALSE, size = 2.3, colour = col_sub) +
  scale_fill_manual(values = c(c1, c2)) + scale_y_continuous(limits = c(-9, 105), breaks = seq(0, 100, 25)) +
  labs(title = "C  GSEA: remove top genes", subtitle = "GO, KEGG, Pfam\n% still FDR < 0.05, same sign",
       x = "Original FDR", y = "% of significant sets") + th
fig <- (pA | pB | pC) + plot_layout(widths = c(1.3, 1, 1), guides = "collect") & theme(legend.position = "top")
ggsave(file.path(d, "Figure_term_robustness.pdf"), fig, width = 190, height = 85, units = "mm")
ggsave(file.path(d, "Figure_term_robustness.png"), fig, width = 190, height = 85, units = "mm", dpi = 300, bg = "white")
fwrite(rbind(cbind(panel = "A_B_ORA", a), cbind(panel = "C_GSEA", b), fill = TRUE), file.path(d, "Figure_term_robustness_source.csv"))
print(a); print(b)
