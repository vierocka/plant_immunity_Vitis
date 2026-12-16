#!/usr/bin/env Rscript
###############################################################################
# Figure_WGCNA_vs_hub_anchored.R  (2026-12-08; BMC revision, response to Reviewer 2 on WGCNA hub genes)
# Inputs: results of WGCNA_hubs_traits_coherence.R (same folder) + data_files/Rlogs_ComBat_protected.csv
# Panels:
#  A  internal coordination (mean pairwise Pearson r, 36 samples) vs module size: 53 WGCNA modules (whole module)
#     and the 7,299 hub-anchored modules (r >= 0.8077); dashed = mean of 200 random gene sets of the same size.
#  B  WGCNA modules with genes ranked by module membership (kME): coordination of the top 10/50/100/500 genes and of
#     the whole module; band = interquartile range of the hub-anchored modules.
#  C  turquoise module (5,499 genes): z-scored expression (protected-ComBat rlog) of 400 genes evenly spaced along the
#     kME ranking; samples ordered by genotype and time; left strip = kME.
# Output: results/WGCNA_hubs_power8_protected/Figure_WGCNA_vs_hub_anchored.{pdf,png}
# Run from plant_immunity_Vitis/.
###############################################################################
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
d <- "06_PCNWA/WGCNA/results/WGCNA_hubs_power8_protected"
col_ha <- "#257de0"; col_wg <- "#f47230"; col_txt <- "#191919"; col_sub <- "#666666"; col_grid <- "#e6e6e6"
th <- theme_minimal(base_size = 9) + theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = col_grid, linewidth = 0.3),
  axis.text = element_text(colour = col_sub), axis.title = element_text(colour = col_txt), plot.title = element_text(face = "bold", size = 10),
  plot.subtitle = element_text(colour = col_sub, size = 8), legend.position = "none")

coh <- fread(file.path(d, "module_coordination_by_kME_tier.csv"))
ha  <- fread(file.path(d, "hub_anchored_modules_coordination.csv"))
wg  <- coh[tier == "all"]
nul <- unique(coh[, .(n, null_mean)])

## A
pA <- ggplot() +
  geom_point(data = ha, aes(n, mean_pairwise_r), colour = col_ha, alpha = 0.15, size = 0.6, stroke = 0) +
  geom_point(data = wg, aes(module_size, mean_pairwise_r), colour = col_wg, size = 2.2, shape = 21, fill = col_wg, stroke = 0.4) +
  geom_line(data = nul, aes(n, null_mean), linetype = "dashed", colour = col_sub, linewidth = 0.4) +
  annotate("text", x = 4, y = 0.99, label = sprintf("hub-anchored modules (n = %s)", format(nrow(ha), big.mark = ",")), hjust = 0, colour = col_ha, size = 2.8) +
  annotate("text", x = 4, y = 0.92, label = sprintf("WGCNA modules, whole module (n = %d)", nrow(wg)), hjust = 0, colour = col_wg, size = 2.8) +
  annotate("text", x = 4, y = 0.06, label = "random gene sets", hjust = 0, colour = col_sub, size = 2.6) +
  annotate("text", x = 4500, y = 0.60, label = "turquoise (5,499)\nblue (3,896)", colour = col_txt, size = 2.4, hjust = 0.8, lineheight = 0.9) +
  annotate("segment", x = 4500, xend = 4700, y = 0.565, yend = 0.51, colour = col_sub, linewidth = 0.3) +
  scale_x_log10(breaks = c(3, 10, 30, 100, 300, 1000, 3000), labels = c("3", "10", "30", "100", "300", "1,000", "3,000")) +
  scale_y_continuous(limits = c(-0.02, 1.02)) +
  labs(title = "A  Coordination vs module size", subtitle = "Mean pairwise r among module genes\nDashed: random gene sets",
       x = "Module size (genes, log scale)", y = "Mean pairwise r") + th

## B
tiers <- c("top10", "top50", "top100", "top500", "all")
coh[, tier := factor(tier, tiers)]
q <- quantile(ha$mean_pairwise_r, c(0.25, 0.5, 0.75))
big <- coh[module %in% c("turquoise", "blue")]
pB <- ggplot(coh, aes(tier, mean_pairwise_r, group = module)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = q[1], ymax = q[3], fill = col_ha, alpha = 0.15) +
  annotate("segment", x = -Inf, xend = Inf, y = q[2], yend = q[2], colour = col_ha, linewidth = 0.5) +
  geom_line(colour = col_wg, alpha = 0.25, linewidth = 0.4) +
  geom_line(data = big, colour = col_wg, linewidth = 1) +
  geom_point(data = big, colour = col_wg, size = 1.8) +
  annotate("text", x = 4.1, y = 0.97, label = "turquoise, blue\n(two largest)", hjust = 0, size = 2.5, colour = col_txt, lineheight = 0.9) +
  scale_x_discrete(labels = c("top 10", "top 50", "top 100", "top 500", "whole\nmodule"), expand = expansion(add = c(0.4, 0.4))) +
  scale_y_continuous(limits = c(0, 1.02)) +
  labs(title = "B  WGCNA modules ranked by kME", subtitle = "One line per module (53)\nBlue band: hub-anchored modules (median, IQR)",
       x = "Genes included (ranked by module membership, kME)", y = "Mean pairwise r") + th

## C
X <- { x <- fread("data_files/Rlogs_ComBat_protected.csv"); m <- as.matrix(x[, -1]); rownames(m) <- x[[1]]; m }
mm <- fread(file.path(d, "module_membership_kME_kWithin.csv"))[module == "turquoise"][order(kME_rank)]
sel <- mm[unique(round(seq(1, .N, length.out = 400)))]
meta <- fread("data_files/sample_metadata.csv")
meta[, genotype := factor(genotype, c("Susceptible", "Rpv12", "Rpv12+1", "Rpv12+1+3"))]
setorder(meta, genotype, time, replicate)
Z <- t(scale(t(X[sel$gene, meta$sample_id]))); Z[Z > 2.5] <- 2.5; Z[Z < -2.5] <- -2.5
hz <- data.table(gene_i = rep(seq_len(nrow(Z)), ncol(Z)), sample_i = rep(seq_len(ncol(Z)), each = nrow(Z)), z = as.vector(Z))
cut09 <- sel[, max(which(kME >= 0.9))]; cut08 <- sel[, max(which(kME >= 0.8))]; cut05 <- sel[, max(which(kME >= 0.5))]
gt_breaks <- meta[, .(mid = mean(.I), end = max(.I)), by = genotype]
pC <- ggplot(hz, aes(sample_i, gene_i, fill = z)) + geom_raster() +
  scale_fill_gradient2(low = "#257de0", mid = "#efefef", high = "#ec4647", midpoint = 0, limits = c(-2.5, 2.5), name = "z-score") +
  geom_vline(xintercept = gt_breaks$end[-4] + 0.5, colour = "white", linewidth = 0.8) +
  geom_hline(yintercept = c(cut09, cut08, cut05) + 0.5, colour = col_txt, linewidth = 0.3, linetype = "dashed") +
  annotate("text", x = 36.8, y = c(cut09, cut08, cut05), label = c("kME 0.9", "kME 0.8", "kME 0.5"), hjust = 0, vjust = 1.2, size = 2.4, colour = col_txt) +
  scale_y_reverse(breaks = c(1, 100, 200, 300, 400), labels = function(b) format(sel$kME_rank[pmin(b, 400)], big.mark = ","), expand = c(0, 0)) +
  scale_x_continuous(breaks = gt_breaks$mid, labels = gt_breaks$genotype, expand = expansion(add = c(0, 6))) +
  labs(title = sprintf("C  Turquoise module (%s genes), ranked by kME", format(nrow(mm), big.mark = ",")),
       subtitle = "Every 14th gene along the ranking; within genotype: 0, 6, 24 hpi x 3 plants. Darkest column = Rpv12+1+3, 6 hpi, plant C",
       x = NULL, y = "kME rank") + th + theme(legend.position = "right", panel.grid = element_blank(), axis.text.x = element_text(size = 7))

fig <- (pA | pB) / pC + plot_layout(heights = c(1, 1.15))
ggsave(file.path(d, "Figure_WGCNA_vs_hub_anchored.pdf"), fig, width = 180, height = 190, units = "mm")
ggsave(file.path(d, "Figure_WGCNA_vs_hub_anchored.png"), fig, width = 180, height = 190, units = "mm", dpi = 300, bg = "white")
fwrite(rbind(data.table(set = "hub_anchored", stat = c("q25", "median", "q75"), mean_pairwise_r = q),
             wg[, .(set = paste0("WGCNA_", module), stat = "whole_module", mean_pairwise_r)]), file.path(d, "Figure_WGCNA_vs_hub_anchored_source_summary.csv"))
cat("done\n")
