#!/usr/bin/env Rscript
# DESeq2: Exp A (count columns 1-7) vs Exp B (columns 8-14), Froussios et al. 2019.
#
# Input : froussios2019_count_matrix_S1-14.tsv  (from froussios2019_count_matrix_and_logCPM.R)
# Output: froussios2019_DESeq2_ExpA_vs_ExpB_results.tsv
#         froussios2019_DESeq2_ExpA_vs_ExpB_volcano.png / .pdf
#
# log2FC is A relative to B (positive = higher in Exp A). Wald test, BH-adjusted
# p-values with DESeq2 independent filtering; plotted log2FC is apeglm-shrunk.
# Usage : Rscript froussios2019_DESeq2_ExpA_vs_ExpB.R [Sample_N ...]   (run from this folder)
#         Optional args drop samples, e.g. "Sample_6"; outputs then get suffix "_noSample_6".

suppressPackageStartupMessages({
  library(data.table); library(DESeq2); library(ggplot2); library(ggrepel)
})
set.seed(1)

drop <- commandArgs(trailingOnly = TRUE)
sfx  <- if (length(drop)) paste0("_no", paste(drop, collapse = "_no")) else ""
padj_cut <- 0.05
lfc_cut  <- 1

# ---- 1. Counts and sample table --------------------------------------------
dt  <- fread("froussios2019_count_matrix_S1-14.tsv")
cnt <- as.matrix(dt[, -1]); rownames(cnt) <- dt$Geneid
stopifnot(ncol(cnt) == 14, !anyNA(cnt), all(cnt == round(cnt)))

coldata <- data.frame(
  experiment = factor(rep(c("A", "B"), each = 7), levels = c("B", "A")),  # B = reference
  row.names  = colnames(cnt))
if (length(drop)) {
  idx <- unlist(lapply(drop, function(d) grep(paste0("^", d, "_"), colnames(cnt))))
  stopifnot(length(idx) == length(drop))
  cat("Dropping:", colnames(cnt)[idx], "\n")
  cnt <- cnt[, -idx]; coldata <- coldata[-idx, , drop = FALSE]
}
print(coldata)

# ---- 2. Pre-filter: >= 10 counts in at least 7 samples (smallest group) ----
keep <- rowSums(cnt >= 10) >= min(table(coldata$experiment))
cat(sprintf("Genes kept by pre-filter: %d of %d\n", sum(keep), length(keep)))

dds <- DESeqDataSetFromMatrix(cnt[keep, ], colData = coldata, design = ~ experiment)
dds <- DESeq(dds, quiet = TRUE)
cat("Size factors:\n"); print(round(sizeFactors(dds), 3))

# ---- 3. Results: A vs B ----------------------------------------------------
res  <- results(dds, contrast = c("experiment", "A", "B"), alpha = padj_cut)
summary(res)
shr  <- lfcShrink(dds, coef = "experiment_A_vs_B", type = "apeglm", quiet = TRUE)

out <- data.table(Geneid = rownames(res), baseMean = res$baseMean,
                  log2FC_A_vs_B = res$log2FoldChange, lfcSE = res$lfcSE,
                  log2FC_shrunk = shr$log2FoldChange, stat = res$stat,
                  pvalue = res$pvalue, padj = res$padj)
out[, call := fifelse(!is.na(padj) & padj < padj_cut & log2FC_shrunk >=  lfc_cut, "up in A",
              fifelse(!is.na(padj) & padj < padj_cut & log2FC_shrunk <= -lfc_cut, "up in B",
                      "not significant"))]
# Rank by |Wald stat|: padj underflows to 0 for the strongest genes, so it cannot break ties
out[, rank := frank(-abs(stat), na.last = "keep", ties.method = "first")]
setorder(out, rank, na.last = TRUE)
fwrite(out, paste0("froussios2019_DESeq2_ExpA_vs_ExpB", sfx, "_results.tsv"), sep = "\t")

n_up <- sum(out$call == "up in A"); n_dn <- sum(out$call == "up in B")
n_sig_any <- sum(out$padj < padj_cut, na.rm = TRUE)
cat(sprintf("padj < %.2f (any LFC): %d genes\n", padj_cut, n_sig_any))
cat(sprintf("padj < %.2f & |shrunk log2FC| >= %g: up in A = %d, up in B = %d\n",
            padj_cut, lfc_cut, n_up, n_dn))
cat("Top 50 genes (by |Wald stat|):\n"); print(head(out[, .(rank, Geneid, baseMean = round(baseMean),
      log2FC_shrunk = round(log2FC_shrunk, 2), padj = signif(padj, 3), call)], 50), nrows = 60)

# ---- 4. Volcano ------------------------------------------------------------
v <- out[!is.na(padj)]
v[, mlp := -log10(pmax(padj, .Machine$double.xmin))]
v[, call := factor(call, levels = c("up in B", "not significant", "up in A"))]
lab <- rbind(head(v[call == "up in A"][order(padj)], 8),
             head(v[call == "up in B"][order(padj)], 8))

cols <- c("up in B" = "#e08a2c", "not significant" = "#c4c7cc", "up in A" = "#2a6ebb")
labs_leg <- c("up in B" = sprintf("Higher in Exp B (n = %s)", format(n_dn, big.mark = ",")),
              "not significant" = "Not significant",
              "up in A" = sprintf("Higher in Exp A (n = %s)", format(n_up, big.mark = ",")))

p <- ggplot(v, aes(log2FC_shrunk, mlp)) +
  geom_point(data = v[call == "not significant"], aes(colour = call),
             size = 0.7, alpha = 0.5, stroke = 0) +
  geom_point(data = v[call != "not significant"], aes(colour = call),
             size = 0.9, alpha = 0.7, stroke = 0) +
  geom_vline(xintercept = c(-lfc_cut, lfc_cut), colour = "grey50", linetype = "dashed", linewidth = 0.4) +
  geom_hline(yintercept = -log10(padj_cut), colour = "grey50", linetype = "dashed", linewidth = 0.4) +
  geom_text_repel(data = lab, aes(label = Geneid), size = 2.6, colour = "grey15",
                  min.segment.length = 0, segment.colour = "grey60", segment.size = 0.3,
                  box.padding = 0.35, max.overlaps = Inf, seed = 1) +
  scale_colour_manual(values = cols, labels = labs_leg, name = NULL,
                      guide = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  labs(x = expression(log[2]~"fold change, Exp A / Exp B (apeglm-shrunk)"),
       y = expression(-log[10]~"adjusted p-value"),
       title = paste0("Froussios 2019: DESeq2, Exp A (samples 1-7) vs Exp B (samples 8-14)", if (length(drop)) paste0(", without ", paste(drop, collapse = ", ")) else ""),
       subtitle = sprintf("%s genes tested; thresholds padj < %.2f and |log2FC| >= %g (dashed); top 8 per side labelled",
                          format(nrow(v), big.mark = ","), padj_cut, lfc_cut)) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "grey92"),
        legend.position = "top", legend.justification = "left",
        plot.subtitle = element_text(size = 8.5, colour = "grey35"))

ggsave(paste0("froussios2019_DESeq2_ExpA_vs_ExpB", sfx, "_volcano.png"), p, width = 8, height = 7, dpi = 200, bg = "white")
ggsave(paste0("froussios2019_DESeq2_ExpA_vs_ExpB", sfx, "_volcano.pdf"), p, width = 8, height = 7, device = cairo_pdf)
cat("Written: froussios2019_DESeq2_ExpA_vs_ExpB", sfx, "_results.tsv, _volcano.png / .pdf\n", sep = "")
