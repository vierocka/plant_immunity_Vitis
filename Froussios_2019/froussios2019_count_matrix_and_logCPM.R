#!/usr/bin/env Rscript
# Build a clean gene x sample count matrix from the featureCounts output
# (Froussios et al. 2019, samples 1-14) and plot per-sample log2 CPM histograms (Samples 1 and 6).
#
# Input : froussios2019_samples_from1_to14_perGene.counts.tsv  (featureCounts v2.1.1)
# Output: froussios2019_count_matrix_S1-14.tsv   (Geneid + 14 integer count columns)
#         froussios2019_log2CPM_hist_S1_S6.png / .pdf
#         froussios2019_RR_plots_3panel.png / .pdf  (A-S1 vs A-S2, A-S1 vs A-S6, A-S1 vs B-S1)
#         froussios2019_sample_correlation_dendrogram.png / .pdf, froussios2019_sample_correlation_pearson.tsv
#
# Usage : Rscript froussios2019_count_matrix_and_logCPM.R   (run from this folder)

suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(ggplot2)
})

in_file  <- "froussios2019_samples_from1_to14_perGene.counts.tsv"
out_mat  <- "froussios2019_count_matrix_S1-14.tsv"
out_plot <- "froussios2019_log2CPM_hist_S1_S6"

# ---- 1. Read; skip the "# Program:featureCounts" comment line --------------
fc <- fread(in_file, skip = "Geneid", sep = "\t", header = TRUE)

# ---- 2. Drop annotation columns 2-6 (Chr, Start, End, Strand, Length) ------
stopifnot(identical(names(fc)[2:6], c("Chr", "Start", "End", "Strand", "Length")))
fc <- fc[, -(2:6)]

# ---- 3. Clean sample names: BAM path -> Sample_N_ERRxxxxxxx ----------------
bam <- names(fc)[-1]
err <- sub(".*/(ERR[0-9]+)_Aligned.*", "\\1", bam)
smp <- sub(".*_(Sample_[0-9]+)/.*", "\\1", bam)
stopifnot(all(grepl("^ERR[0-9]+$", err)), all(grepl("^Sample_[0-9]+$", smp)))
setnames(fc, c("Geneid", paste0(smp, "_", err)))

# ---- 4. Sanity checks ------------------------------------------------------
stopifnot(!anyDuplicated(fc$Geneid), !anyNA(fc))
cnt <- as.matrix(fc[, -1]); rownames(cnt) <- fc$Geneid
stopifnot(all(cnt >= 0), all(cnt == round(cnt)))
storage.mode(cnt) <- "integer"

# Column sums must equal featureCounts "Assigned" reads in the .summary file
summ <- fread(paste0(in_file, ".summary"))
assigned <- unlist(summ[Status == "Assigned", -1])
stopifnot(all(colSums(cnt) == assigned))

fwrite(data.table(Geneid = rownames(cnt), cnt), out_mat, sep = "\t")

cat(sprintf("Count matrix: %d genes x %d samples -> %s\n", nrow(cnt), ncol(cnt), out_mat))
cat(sprintf("Genes with zero counts in all samples: %d\n", sum(rowSums(cnt) == 0)))
print(data.frame(library_size_M = round(colSums(cnt) / 1e6, 1)))

# ---- 5. log2 CPM (edgeR, TMM-normalised library sizes, prior.count = 2) ----
dge <- DGEList(cnt)
keep <- filterByExpr(dge, group = rep(1, ncol(dge)))   # remove low-count genes
dge <- dge[keep, , keep.lib.sizes = FALSE]
dge <- normLibSizes(dge, method = "TMM")
lcpm <- cpm(dge, log = TRUE, prior.count = 2)
cat(sprintf("Genes kept by filterByExpr: %d of %d\n", sum(keep), length(keep)))

# ---- 6. Per-sample histograms of log2 CPM, Sample 1 and Sample 6 ----------
# log2 CPM over ALL genes (raw library sizes, prior.count = 2), coloured by
# whether filterByExpr keeps the gene -- the standard edgeR/limma QC view
# (Law et al. 2016, F1000Research 5:1408).
lcpm_all <- cpm(DGEList(cnt), log = TRUE, prior.count = 2)

samples <- grep("^Sample_(1|6)_", colnames(lcpm_all), value = TRUE)
df <- rbindlist(lapply(samples, function(s) data.table(
  sample = gsub("_", " ", s), log2cpm = lcpm_all[, s],
  status = factor(ifelse(keep, "kept by filterByExpr", "removed (low count)"),
                  levels = c("removed (low count)", "kept by filterByExpr")))))
df[, sample := factor(sample, levels = gsub("_", " ", samples))]

for (s in levels(df$sample)) {
  d <- df[sample == s]
  cat(sprintf("%s: median log2 CPM kept genes = %.2f; genes with 0 counts = %d\n",
              s, median(d[status == "kept by filterByExpr", log2cpm]),
              sum(cnt[, sub(" ", "_", sub(" ", "_", s))] == 0)))
}

p <- ggplot(df, aes(log2cpm, fill = status)) +
  geom_histogram(binwidth = 0.25, boundary = 0, colour = "white", linewidth = 0.1) +
  facet_wrap(~ sample, ncol = 1) +
  scale_fill_manual(values = c("removed (low count)" = "#b8bcc2",
                               "kept by filterByExpr" = "#2a6ebb"), name = NULL) +
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.05))) +
  labs(x = "log2 CPM (prior.count = 2)", y = "Number of genes",
       title = "Froussios 2019: log2 CPM distribution per sample",
       subtitle = sprintf("All %s genes; spike at far left = genes with 0 counts",
                          format(nrow(cnt), big.mark = ","))) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = "grey92"),
        strip.text = element_text(face = "bold", hjust = 0),
        legend.position = "top", legend.justification = "left",
        plot.subtitle = element_text(size = 9, colour = "grey35"))

ggsave(paste0(out_plot, ".png"), p, width = 7, height = 6.5, dpi = 200, bg = "white")
ggsave(paste0(out_plot, ".pdf"), p, width = 7, height = 6.5, device = cairo_pdf)
cat("Plot written:", paste0(out_plot, c(".png", ".pdf")), "\n")

# ---- 7. Replicate-vs-replicate (R-R) plots, one figure, 3 panels ----------
# Exp A = count columns 1-7 (Sample_1..7), Exp B = columns 8-14 (Sample_8..14).
# Uses lcpm from section 5 (filterByExpr-kept genes, TMM, prior.count = 2).
expA <- colnames(lcpm)[1:7]
expB <- colnames(lcpm)[8:14]
stopifnot(length(expB) == 7)
lab <- function(s, exp, i) sprintf("Exp %s S%d (%s)", exp, i, sub(".*_", "", s))

pairs <- list(
  list(x = expA[1], y = expA[2], xl = lab(expA[1], "A", 1), yl = lab(expA[2], "A", 2)),
  list(x = expA[1], y = expA[6], xl = lab(expA[1], "A", 1), yl = lab(expA[6], "A", 6)),
  list(x = expA[1], y = expB[1], xl = lab(expA[1], "A", 1), yl = lab(expB[1], "B", 1)))

rr <- rbindlist(lapply(pairs, function(pp) {
  x <- lcpm[, pp$x]; y <- lcpm[, pp$y]
  data.table(panel = sprintf("%s vs %s\nr = %.3f, ρ = %.3f", pp$yl, pp$xl,
                             cor(x, y), cor(x, y, method = "spearman")),
             x = x, y = y)
}))
rr[, panel := factor(panel, levels = unique(panel))]
for (lv in levels(rr$panel)) cat(gsub("\n", "  ", lv), "\n")

lims <- range(c(rr$x, rr$y))
p_rr <- ggplot(rr, aes(x, y)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey55", linewidth = 0.5, linetype = "dashed") +
  geom_point(colour = "#2a6ebb", alpha = 0.2, size = 0.5, stroke = 0) +
  facet_wrap(~ panel, nrow = 1) +
  coord_equal(xlim = lims, ylim = lims) +
  labs(x = "log2 CPM, Exp A S1 (ERR1811888)", y = "log2 CPM, compared sample (see panel title)",
       title = "Froussios 2019: replicate vs replicate (R-R) plots",
       subtitle = sprintf("edgeR log2 CPM (TMM, prior.count = 2), %s genes passing filterByExpr; dashed = y = x; Exp A = samples 1-7, Exp B = samples 8-14",
                          format(nrow(lcpm), big.mark = ","))) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "grey92"),
        panel.border = element_rect(colour = "grey80", fill = NA, linewidth = 0.4),
        strip.text = element_text(face = "bold", size = 9.5),
        plot.subtitle = element_text(size = 8, colour = "grey35"))

ggsave("froussios2019_RR_plots_3panel.png", p_rr, width = 13, height = 5.2, dpi = 200, bg = "white")
ggsave("froussios2019_RR_plots_3panel.pdf", p_rr, width = 13, height = 5.2, device = cairo_pdf)
cat("Plot written: froussios2019_RR_plots_3panel.png / .pdf\n")

# ---- 8. Sample-sample correlation, hierarchical clustering, dendrogram ------
# Pearson correlation of log2 CPM (section 5: filterByExpr genes, TMM,
# prior.count = 2) across all 14 samples; distance = 1 - r; average linkage.
suppressPackageStartupMessages(library(pheatmap))

short <- sprintf("%s S%d (%s)", rep(c("A", "B"), each = 7), rep(1:7, 2),
                 sub(".*_", "", colnames(lcpm)))
lc <- lcpm; colnames(lc) <- short

cm <- cor(lc, method = "pearson")
hc <- hclust(as.dist(1 - cm), method = "average")
fwrite(data.table(sample = rownames(cm), round(cm, 5)),
       "froussios2019_sample_correlation_pearson.tsv", sep = "\t")

# Robustness: Spearman correlation must give the same top-level split
hc_s <- hclust(as.dist(1 - cor(lc, method = "spearman")), method = "average")
k2   <- cutree(hc, k = 2); k2_s <- cutree(hc_s, k = 2)
cat("\nCluster membership (k = 2, Pearson / Spearman):\n")
print(data.frame(Pearson = k2, Spearman = k2_s[names(k2)]))
cat(sprintf("Cophenetic correlation (Pearson tree): %.3f\n", cor(cophenetic(hc), as.dist(1 - cm))))
off <- cm[upper.tri(cm)]
cat(sprintf("Pairwise r range: %.3f - %.3f\n", min(off), max(off)))
grpA <- grepl("^A", short)
cat(sprintf("Mean r within A = %.3f, within B = %.3f, A vs B = %.3f\n",
            mean(cm[grpA, grpA][upper.tri(cm[grpA, grpA])]),
            mean(cm[!grpA, !grpA][upper.tri(cm[!grpA, !grpA])]),
            mean(cm[grpA, !grpA])))

ann <- data.frame(Experiment = factor(ifelse(grpA, "Exp A (1-7)", "Exp B (8-14)")),
                  row.names = short)
ann_col <- list(Experiment = c("Exp A (1-7)" = "#2a6ebb", "Exp B (8-14)" = "#e08a2c"))
pal <- colorRampPalette(c("#f7fbff", "#c6dbef", "#6baed6", "#2171b5", "#08306b"))(100)

for (dev in c("png", "pdf")) {
  f <- paste0("froussios2019_sample_correlation_dendrogram.", dev)
  pheatmap(cm, cluster_rows = hc, cluster_cols = hc, color = pal,
           annotation_col = ann, annotation_row = ann, annotation_colors = ann_col,
           display_numbers = TRUE, number_format = "%.3f", fontsize_number = 6.5,
           number_color = ifelse(cm >= 0.97, "white", "grey20"),
           border_color = "white", treeheight_row = 70, treeheight_col = 70,
           main = sprintf("Froussios 2019: sample-sample Pearson correlation, log2 CPM (%s genes)\nAverage-linkage clustering on 1 - r",
                          format(nrow(lcpm), big.mark = ",")),
           filename = f, width = 11, height = 10)
}
cat("Plot written: froussios2019_sample_correlation_dendrogram.png / .pdf\n")
