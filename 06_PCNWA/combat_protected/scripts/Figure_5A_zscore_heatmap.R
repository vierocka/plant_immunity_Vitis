## R2.M5: redraw Figure 5A as z-scores of expression values for all 4 genotypes x 3 time points (BMC revision, 2026-12-09).
## Genes: the 18-gene set of Figure_5_rebuild_18genes.R (same IDs and labels).
## Values: protected-ComBat rlog (data_files/Rlogs_ComBat_protected.csv; same matrix as PCA), z-scored per gene across all
## 36 samples; columns = individual samples (3 plants) ordered genotype x time. Panel B: condition means of the same z-scores.
## Cell marks (panel B): * = DE vs Susceptible at that time point (canonical DESeq2, FDR < 0.05 & |apeglm log2FC| > 1).
## Sensitivity: z-scores from uncorrected rlog (data_files/Rlogs.csv) correlated with the shown values (printed + CSV).
## Output: 06_PCNWA/combat_protected/figures/Figure_5A_zscore_heatmap.{pdf,png} + source CSVs. Not copied to Figures_main.
suppressMessages({library(ComplexHeatmap); library(circlize); library(data.table); library(grid)})
od <- "06_PCNWA/combat_protected/figures"
gene_df <- data.table(
  id = c("Vitvi17g00964","Vitvi09g04475","Vitvi01g04419","Vitvi12g01277","Vitvi07g02294","Vitvi19g00098","Vitvi09g04536",
         "Vitvi09g01951","Vitvi17g04216","Vitvi14g03033","Vitvi07g01908","Vitvi18g04640","Vitvi16g01127","Vitvi07g01847",
         "Vitvi13g00189","Vitvi01g01751","Vitvi12g02607","Vitvi05g00637"),
  label = c("SOBIR1","LRIP1","RLP34","BAK1-like","MIK2-like","MRH1","GSO2","RGI1","EDS1","SAG101","PAD4","LAZ5","SARD4",
            "WRKY51","WRKY55","FER","MVA3.30","ACD6"),
  group = c(rep("LRIP1/SOBIR1 network", 8), rep("EDS1-SAG101-PAD4 network", 3), rep("Other immunity-related", 7)))
md <- fread("data_files/sample_metadata.csv")
G <- c("Susceptible", "Rpv12", "Rpv12+1", "Rpv12+1+3")
md[, genotype := factor(genotype, levels = G)][, time := factor(time, levels = c(0, 6, 24))]
setorder(md, genotype, time, replicate)
rd <- function(f) { x <- fread(f); m <- as.matrix(x[, -1]); rownames(m) <- x[[1]]; m[gene_df$id, md$sample_id] }
zr <- function(m) t(scale(t(m)))
zp <- zr(rd("data_files/Rlogs_ComBat_protected.csv")); zu <- zr(rd("data_files/Rlogs.csv"))
sens <- data.table(gene = gene_df$label, r_protected_vs_uncorrected = sapply(seq_len(nrow(zp)), function(i) cor(zp[i, ], zu[i, ])))
cat("z-score correlation protected vs uncorrected rlog per gene: median", round(median(sens$r_protected_vs_uncorrected), 3),
    "range", round(range(sens$r_protected_vs_uncorrected), 3), "\n")
rownames(zp) <- gene_df$label
cond <- paste(md$genotype, md$time, sep = "_")
zm <- sapply(unique(cond), function(k) rowMeans(zp[, cond == k, drop = FALSE]))
## DE marks
r <- fread("02_Normalization_and_DGEA/DESeq2_classic/results/DGEA_reanalysis/DESeq2_all_gene_results.csv")[gene %in% gene_df$id]
de <- matrix("", nrow(zm), ncol(zm), dimnames = dimnames(zm))
for (i in seq_len(nrow(r))) if (r$DE_primary[i]) de[gene_df$label[match(r$gene[i], gene_df$id)], paste(r$genotype[i], r$timing[i], sep = "_")] <- "*"
fwrite(data.table(gene = rownames(zp), zp), file.path(od, "Figure_5A_zscore_source_samples.csv"))
fwrite(data.table(gene = rownames(zm), round(zm, 3)), file.path(od, "Figure_5A_zscore_source_condition_means.csv"))
fwrite(sens, file.path(od, "Figure_5A_zscore_sensitivity_uncorrected.csv"))
## colours (validated palette: blue #257de0 / neutral #efefef / red #ec4647; genotype hues fixed order)
colf <- colorRamp2(c(-2, 0, 2), c("#257de0", "#efefef", "#ec4647"))
gcol <- c(Susceptible = "dimgray", Rpv12 = "goldenrod", `Rpv12+1` = "salmon", `Rpv12+1+3` = "cornflowerblue")   # 2026-12-11: manuscript genotype colours (Figure 1, PCA/AED scripts)
tsym <- c(`0` = 16, `6` = 17, `24` = 15)   # 2026-12-11 VK: time as black symbols on white (circle 0, triangle 6, square 24 hpi), not grey shades
TSYM_SIZE <- unit(2.2, "mm"); TROW_H <- unit(3, "mm")
mk_tlegend <- function() Legend(title = "Time (hpi)", labels = names(tsym), type = "points", pch = unname(tsym),
  legend_gp = gpar(col = "black"), background = "white", size = TSYM_SIZE,
  grid_height = TSYM_SIZE + unit(2, "mm"), grid_width = TSYM_SIZE + unit(2, "mm"))
grcol <- c("LRIP1/SOBIR1 network" = "#0072B2", "EDS1-SAG101-PAD4 network" = "#D55E00", "Other immunity-related" = "#009E73")
row_ha <- rowAnnotation(Group = gene_df$group, col = list(Group = grcol), show_annotation_name = FALSE,
                        annotation_legend_param = list(Group = list(title = "Gene group")))
mkcol <- function(gv, tv, nm = TRUE) HeatmapAnnotation(show_annotation_name = nm, Genotype = gv,
  `Time (hpi)` = anno_simple(as.character(tv), col = c(`0` = "white", `6` = "white", `24` = "white"), pch = unname(tsym[as.character(tv)]),
                             pt_size = TSYM_SIZE, pt_gp = gpar(col = "black"), height = TROW_H),
  col = list(Genotype = gcol),
  annotation_legend_param = list(Genotype = list(at = G,   # 2026-12-14 VK: genotype names italic in the key, as in the other figures
    labels = expression(Susceptible, italic("Rpv12"), italic("Rpv12+1"), italic("Rpv12+1+3")))),
  annotation_name_gp = gpar(fontsize = 8), simple_anno_size = unit(3, "mm"))
hA <- Heatmap(zp, name = "z-score", col = colf, cluster_rows = FALSE, cluster_columns = FALSE,
  column_split = md$genotype, row_split = factor(gene_df$group, levels = names(grcol)), row_title = c("LRIP1/SOBIR1", "EDS1-SAG101-PAD4", "Other immunity"),
  row_title_gp = gpar(fontsize = 8, fontface = c("italic", "italic", "plain")), row_title_rot = 90,   # gene-group titles italic, "Other immunity" plain
  top_annotation = mkcol(md$genotype, md$time, FALSE), show_column_names = FALSE, show_row_names = FALSE,
  row_names_gp = gpar(fontsize = 8), column_title_gp = gpar(fontsize = 9), border = TRUE,
  rect_gp = gpar(col = "white", lwd = 0.5), column_title = "A  Individual samples")
cg <- sub("_.*", "", colnames(zm)); ct <- sub(".*_", "", colnames(zm))
hB <- Heatmap(zm, name = "mean z", col = colf, cluster_rows = FALSE, cluster_columns = FALSE, show_heatmap_legend = FALSE,
  column_split = factor(cg, levels = G), row_split = factor(gene_df$group, levels = names(grcol)), row_title = NULL,
  top_annotation = mkcol(factor(cg, levels = G), factor(ct, levels = c(0, 6, 24))), show_column_names = FALSE,
  row_names_gp = gpar(fontsize = 8, fontface = "italic"),   # 2026-12-11: gene names italic (transcript levels; R1.3, R2.m3) column_title_gp = gpar(fontsize = 9), border = TRUE, rect_gp = gpar(col = "white", lwd = 0.5),
  cell_fun = function(j, i, x, y, w, h, fill) if (de[i, j] == "*") grid.text("*", x, y, gp = gpar(fontsize = 9)),
  column_title = "B  Condition means; * DE vs Susceptible")
for (dev in c("pdf", "png")) {
  f <- file.path(od, paste0("Figure_5A_zscore_heatmap.", dev))
  if (dev == "pdf") pdf(f, width = 180 / 25.4, height = 110 / 25.4) else png(f, width = 180, height = 110, units = "mm", res = 300)
  draw(hA + hB, ht_gap = unit(5, "mm"), merge_legends = TRUE, heatmap_legend_side = "right", annotation_legend_side = "right",
       annotation_legend_list = list(mk_tlegend()))
  dev.off() }
