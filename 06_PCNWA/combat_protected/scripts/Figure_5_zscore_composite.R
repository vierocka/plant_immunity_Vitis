## Figure 5 with panel A redrawn as z-scores of expression values across all four genotypes (Reviewer 2, comment M5).
## Panel A: data and heatmaps from Figure_5A_zscore_heatmap.R (protected-ComBat rlog, per-gene z-scores over 36 libraries;
##          condition means with * = DE vs susceptible, DESeq2 FDR < 0.05 and |log2FC| > 1), drawn with the manuscript's
##          genotype colours (Figure 1: Rpv12 goldenrod, Rpv12+1 salmon, Rpv12+1+3 cornflower blue, susceptible dim gray).
## Panels B, C: unchanged objects Pb, Pc of Figure_5_rebuild_18genes.R (STRING network, gene table), built with all of that
##          script's file writes disabled (it otherwise overwrites Figure_5_rebuild.* and copies into Figures_main).
## Output: 06_PCNWA/combat_protected/figures/Figure_5_zscore_composite.{png,tiff,pdf}; nothing is copied into the manuscript folder.
## Run from plant_immunity_Vitis/:  Rscript 06_PCNWA/combat_protected/scripts/Figure_5_zscore_composite.R
sdir <- "06_PCNWA/combat_protected/scripts"
grDevices::pdf(NULL)   # null default device: no stray Rplots.pdf

## ---- panels B and C (file writes disabled) ----
rb <- new.env()
for (f in c("ggsave", "cairo_pdf", "file.copy", "message")) assign(f, function(...) invisible(NULL), envir = rb)
assign("dev.off", function(...) invisible(NULL), envir = rb)
assign("print", function(x, ...) invisible(x), envir = rb)
sys.source(file.path(sdir, "Figure_5_rebuild_18genes.R"), envir = rb)
Pb <- rb$Pb; Pc <- rb$Pc; PT_ADD <- rb$PT_ADD
suppressMessages({library(ComplexHeatmap); library(circlize); library(data.table); library(grid); library(cowplot); library(ggplot2)})

## ---- panel A: z-score code of Figure_5A_zscore_heatmap.R up to its drawing loop, manuscript colours, larger text ----
za <- readLines(file.path(sdir, "Figure_5A_zscore_heatmap.R"))
za <- za[seq_len(grep("^for \\(dev in", za) - 1)]
za <- sub('^gcol <- .*$', 'gcol <- c(Susceptible = "dimgray", Rpv12 = "goldenrod", `Rpv12+1` = "salmon", `Rpv12+1+3` = "cornflowerblue")', za)
za <- gsub("fontsize = 8", "fontsize = 12", za, fixed = TRUE)
za <- gsub("fontsize = 9", "fontsize = 13", za, fixed = TRUE)
za <- sub('column_title = "A  Individual samples"', 'column_title = "Individual libraries"', za, fixed = TRUE)
za <- sub('column_title = "B  Condition means; \\* DE vs Susceptible"', 'column_title = "Condition means"', za)
za <- sub('fwrite\\(.*$', 'invisible(NULL)', za)   # source tables already written by Figure_5A_zscore_heatmap.R
za <- sub('simple_anno_size = unit(3, "mm"))', 'simple_anno_size = unit(5, "mm"), gap = unit(1, "mm"))', za, fixed = TRUE)
za <- sub('TSYM_SIZE <- unit(2.2, "mm"); TROW_H <- unit(3, "mm")', 'TSYM_SIZE <- unit(3, "mm"); TROW_H <- unit(5, "mm")', za, fixed = TRUE)   # 2026-12-11 time symbols
stopifnot(any(grepl('TROW_H <- unit(5, "mm")', za, fixed = TRUE)), any(grepl('anno_simple', za, fixed = TRUE)), any(grepl('unit(5, "mm")', za, fixed = TRUE)), any(grepl('"dimgray"', za)), any(grepl('"Condition means"', za)), any(grepl('"Individual libraries"', za)))
eval(parse(text = za))
ht_opt(legend_title_gp = gpar(fontsize = 13, fontface = "bold"), legend_labels_gp = gpar(fontsize = 12))
cowplot::set_null_device("cairo")   # 2026-12-14: gridtext (panel C header) measured with a Cairo null device, as in Figure 4
right_col <- plot_grid(Pb, Pc, ncol = 1, rel_heights = c(1.3, 1), labels = c("B", "C"), label_size = 14 + PT_ADD) +
  theme(plot.background = element_rect(fill = "white", color = NA))
## panel A is drawn directly into the device (a grabbed ComplexHeatmap grob failed to replay inside cowplot: viewport not found)
compose <- function() {
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(1, 2, widths = unit(c(25, 20), "null"))))
  pushViewport(viewport(layout.pos.col = 1))
  draw(hA + hB, ht_gap = unit(6, "mm"), merge_legends = TRUE, heatmap_legend_side = "right", annotation_legend_side = "right",
       padding = unit(c(4, 8, 4, 2), "mm"), newpage = FALSE, annotation_legend_list = list(mk_tlegend()))
  grid.text("A", x = unit(2, "mm"), y = unit(1, "npc") - unit(2, "mm"), just = c("left", "top"), gp = gpar(fontsize = 14 + PT_ADD, fontface = "bold"))
  upViewport()
  pushViewport(viewport(layout.pos.col = 2)); base::print(right_col, newpage = FALSE); upViewport(2)
}
od <- "06_PCNWA/combat_protected/figures"
grDevices::png(file.path(od, "Figure_5_zscore_composite.png"), width = 45, height = 20, units = "cm", res = 300); compose(); grDevices::dev.off()
grDevices::tiff(file.path(od, "Figure_5_zscore_composite.tiff"), width = 45, height = 20, units = "cm", res = 600, compression = "lzw"); compose(); grDevices::dev.off()
grDevices::cairo_pdf(file.path(od, "Figure_5_zscore_composite.pdf"), width = 45 / 2.54, height = 20 / 2.54); compose(); grDevices::dev.off()
cat("Figure_5_zscore_composite written to", od, "\n")
