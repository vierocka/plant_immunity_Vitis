#!/usr/bin/env Rscript
###############################################################################
# 08_GO_enrichment / 12_figure_GSEA_dotplot.R   (2026-12-14, VK request: GO enrichment plot by contrast)
#
# New Additional file figure [GOF]: GSEA of GO biological processes for the 9 resistant-vs-susceptible contrasts.
# VK decisions 2026-12-14: columns = 9 vs-susceptible contrasts; two panels (A top terms, B defense-related); new Additional file.
#
# Input  : results/GSEA/GSEA_all.tsv.gz (Wald ranking, primary) and results/GSEA_lfc_fdr/GSEA_all.tsv.gz (sensitivity ranking),
#          both from 06_GSEA_fgsea.R; collection GO_TAIR (the source of the NES/FDR values in the Results text).
# Significant = FDR < 0.05 under both rankings with the same sign of NES (Methods; Table S[GO] column
#          FDR05_both_rankings_same_direction). Ribosome-related sets excluded (Table S[GO] flag ribosome_related_not_interpreted;
#          the only set type with a batch association in 10_batch_check_gene_sets.R).
# Panel A: per contrast, the 5 significant terms with the largest |NES|; union over contrasts; near-duplicates collapsed:
#          a term is dropped when its propagated TAIR gene set has Jaccard >= 0.5 with an already kept term (terms kept in
#          order of their smallest Wald FDR).
# Panel B: defense-related terms (name matches DEFENSE_RE) significant in >= 1 contrast, plus all GO terms named in the Results;
#          collapsed as in A, except that the Results terms are always kept.
# Point  : fill = NES (Wald), size = -log10 FDR (Wald, capped at 15), black outline = significant under both rankings,
#          faint = not significant; blank = set not tested in that contrast (size outside 15-500 among tested genes).
# Batch  : (VK 2026-12-14) terms marked "\u00a7" when batch-associated: one-sided Wilcoxon test of the gene-wise batch LRT
#          statistic, set genes vs other genes, BH across all GO_TAIR sets tested, < 0.05 (13_batch_association_all_sets.R).
# Output : BMC_PlantBiology/revision_work/Additional_file_[GOF]_FigureS[GOF].{png,pdf} (Cairo) and
#          results/figure_GSEA_dotplot/source_data.csv
# Run from plant_immunity_Vitis/:  Rscript 08_GO_enrichment/scripts/12_figure_GSEA_dotplot.R
###############################################################################
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(ggtext); library(patchwork); library(GO.db) })

TOP_N <- 5L; JACCARD_MAX <- 0.5; FDR_CUT <- 0.05; SIZE_CAP <- 15
DEFENSE_RE <- paste("defen[cs]e", "immun", "hypersensitive", "salicylic", "jasmonic", "systemic acquired", "induced systemic",
                    "response to fungus", "response to oomycete", "response to bacteri", "response to other organism",
                    "interspecies interaction", "chitin", "programmed cell death", "respiratory burst", "reactive oxygen",
                    "callose", "camalexin", "phytoalexin", "pattern recognition", "symbiont", "wounding", sep = "|")
RESULTS_TERMS <- c("positive regulation of defense response", "plant-type hypersensitive response",
                   "defense response to fungus", "response to jasmonic acid")
outd <- "08_GO_enrichment/results/figure_GSEA_dotplot"; dir.create(outd, showWarnings = FALSE, recursive = TRUE)
figd <- "../draft/Sections_by_VK/BMC_PlantBiology/revision_work"; stopifnot(dir.exists(figd))

## ---- data ----------------------------------------------------------------------------
key <- c("contrast", "pathway")
w <- fread("08_GO_enrichment/results/GSEA/GSEA_all.tsv.gz")[family == "vsSusc" & collection == "GO_TAIR"]
l <- fread("08_GO_enrichment/results/GSEA_lfc_fdr/GSEA_all.tsv.gz")[family == "vsSusc" & collection == "GO_TAIR",
                                                                     .(contrast, pathway, NES_l = NES, FDR_l = padj)]
d <- merge(w[, .(contrast, pathway, term, size, NES, FDR = padj)], l, by = key, all.x = TRUE)
d[, sig := FDR < FDR_CUT & !is.na(FDR_l) & FDR_l < FDR_CUT & sign(NES) == sign(NES_l)]
d <- d[!grepl("ribosom", term, ignore.case = TRUE)]
d[, c("genotype", "hpi") := tstrsplit(sub("_vs_Susc_", "|", contrast), "|", fixed = TRUE)]
d[, hpi := as.integer(sub("hpi", "", hpi))]
stopifnot(uniqueN(d$contrast) == 9L, d[, all(genotype %in% c("Rpv12", "Rpv12+1", "Rpv12+1+3"))])

# the Results text must be reproduced (NES and FDR as printed, 2 significant digits)
chk <- function(ct, tm, nes, fdr) { x <- d[contrast == ct & term == tm]; stopifnot(nrow(x) == 1L,
  abs(x$NES - nes) < 0.005, signif(x$FDR, 2) == fdr, x$sig) }
chk("Rpv12_vs_Susc_0hpi", "positive regulation of defense response", 2.07, 1.7e-8)
chk("Rpv12_vs_Susc_0hpi", "plant-type hypersensitive response", 1.92, 1.6e-7)

## ---- gene sets for redundancy (propagated TAIR sets, as in 06) --------------------------
anc <- as.list(GOBPANCESTOR)
g2g <- fread("08_GO_enrichment/results/annotations/gene2GO_BP_TAIR_GAF.tsv")[GO.ID %in% names(anc)]
g2g <- g2g[, .(GO.ID = unique(c(GO.ID, unlist(anc[GO.ID], use.names = FALSE)))), by = gene][GO.ID != "all"]
sets <- lapply(split(g2g$gene, g2g$GO.ID), unique)
jac <- function(a, b) length(intersect(sets[[a]], sets[[b]])) / length(union(sets[[a]], sets[[b]]))
collapse <- function(ids, keep_always = character(0)) {
  best <- d[pathway %in% ids, .(minFDR = min(FDR)), by = pathway][order(-(pathway %in% keep_always), minFDR)]
  kept <- character(0); dropped <- list()
  for (p in best$pathway) {
    j <- vapply(kept, function(k) jac(p, k), 0)
    if (p %in% keep_always || !length(kept) || max(j) < JACCARD_MAX) kept <- c(kept, p) else
      dropped[[p]] <- kept[which.max(j)] }
  list(kept = kept, dropped = dropped) }

## ---- term selection ------------------------------------------------------------------------
candA <- unique(d[sig == TRUE][order(-abs(NES)), head(.SD, TOP_N), by = contrast]$pathway)
A <- collapse(candA)
res_ids <- unique(d[term %in% RESULTS_TERMS, pathway]); stopifnot(length(res_ids) == length(RESULTS_TERMS))
candB <- unique(c(d[sig == TRUE & grepl(DEFENSE_RE, term, ignore.case = TRUE), pathway], res_ids))
B <- collapse(candB, keep_always = res_ids)
cat(sprintf("Panel A: %d candidates -> %d terms; Panel B: %d candidates -> %d terms\n",
            length(candA), length(A$kept), length(candB), length(B$kept)))
for (nm in c("A", "B")) { dr <- get(nm)$dropped; if (length(dr)) cat(nm, "collapsed:\n",
  paste0("  ", Term(names(dr)), "  ->  ", Term(unlist(dr)), collapse = "\n"), "\n") }

## ---- batch association (VK 2026-12-14: mark with a symbol; flag from 13_batch_association_all_sets.R, i.e. BH across all
## GO_TAIR sets tested, as in Table S[GO] sheet Batch_association) --------------------------------------------------------
bt <- fread("08_GO_enrichment/results/batch_association/set_batch_association.tsv")[collection == "GO_TAIR",
        .(pathway = set_ID, frac_batch = frac_batch_set, batch_AUC, batch_FDR, batch_assoc = batch_associated)]
plotted <- unique(c(A$kept, B$kept)); stopifnot(all(plotted %in% bt$pathway))
cat("batch-associated plotted terms:", bt[pathway %in% plotted & batch_assoc == TRUE, .N], "of", length(plotted), "\n")
print(bt[pathway %in% plotted][order(batch_FDR), .(term = Term(pathway), frac_batch = round(frac_batch, 2), batch_FDR = signif(batch_FDR, 2), batch_assoc)])
d <- merge(d, bt, by = "pathway", all.x = TRUE)

## ---- plot --------------------------------------------------------------------------------------
geno_md <- c(Rpv12 = "*Rpv12*", `Rpv12+1` = "*Rpv12+1*", `Rpv12+1+3` = "*Rpv12+1+3*")
lim <- ceiling(max(abs(d[pathway %in% c(A$kept, B$kept), NES])) * 10) / 10
panel <- function(ids, title) {
  x <- d[pathway %in% ids]
  m <- dcast(x, pathway ~ contrast, value.var = "NES", fill = 0)
  ord <- m$pathway[hclust(dist(as.matrix(m[, -1])), method = "average")$order]
  x[, term_f := factor(pathway, levels = ord, labels = d[match(ord, pathway), paste0(term, ifelse(batch_assoc, " \u00a7", ""))])]
  x[, geno_f := factor(genotype, levels = names(geno_md))]
  x[, hpi_f := factor(paste(hpi, "hpi"), levels = c("0 hpi", "6 hpi", "24 hpi"))]
  x[, logq := pmin(-log10(FDR), SIZE_CAP)]
  x[, sig_f := factor(ifelse(sig, "yes", "no"), levels = c("yes", "no"))]
  ggplot(x, aes(geno_f, term_f)) +
    geom_point(aes(fill = NES, size = logq, alpha = sig_f, colour = sig_f), shape = 21, stroke = 0.5) +
    facet_grid(. ~ hpi_f) +
    scale_fill_gradient2(low = "#2166AC", mid = "grey92", high = "#B2182B", midpoint = 0, limits = c(-lim, lim),
                         name = "NES") +
    scale_size_continuous(range = c(0.8, 5.5), limits = c(0, SIZE_CAP), breaks = c(2, 5, 10, 15),
                          labels = c("2", "5", "10", "≥ 15"), name = "−log<sub>10</sub> FDR") +
    scale_alpha_manual(values = c(yes = 1, no = 0.35), name = "FDR < 0.05,<br>both rankings", drop = FALSE) +
    scale_colour_manual(values = c(yes = "black", no = "grey60"), name = "FDR < 0.05,<br>both rankings", drop = FALSE) +
    scale_x_discrete(labels = geno_md) +
    labs(title = title, x = NULL, y = NULL) +
    theme_bw(base_size = 10) +
    theme(axis.text.x = element_markdown(angle = 45, hjust = 1), strip.background = element_rect(fill = "grey90"),
          legend.title = element_markdown(size = 9), panel.grid.major = element_line(colour = "grey93"),
          plot.title = element_text(face = "bold", size = 11), plot.title.position = "plot") }

pA <- panel(A$kept, "A   Top GO biological processes per contrast")
pB <- panel(B$kept, "B   Defense-related GO biological processes")
fig <- (pA / pB) + plot_layout(heights = c(length(A$kept), length(B$kept)), guides = "collect") +
  plot_annotation(caption = "\u00a7 batch-associated gene set (see legend)",
                  theme = theme(plot.caption = element_text(size = 9, hjust = 0, colour = "grey20")))
h_cm <- 4.5 + 0.42 * (length(A$kept) + length(B$kept))
ff <- file.path(figd, "Additional_file_[GOF]_FigureS[GOF]")
ggsave(paste0(ff, ".png"), fig, width = 19, height = h_cm, units = "cm", dpi = 300, device = grDevices::png, type = "cairo", bg = "white")
ggsave(paste0(ff, ".pdf"), fig, width = 19, height = h_cm, units = "cm", device = cairo_pdf)

src <- rbind(cbind(panel = "A", d[pathway %in% A$kept]), cbind(panel = "B", d[pathway %in% B$kept]))
setnames(src, c("NES", "FDR", "NES_l", "FDR_l", "sig"), c("NES_Wald", "FDR_Wald", "NES_lfcFDR", "FDR_lfcFDR", "FDR05_both_rankings"))
fwrite(src[order(panel, pathway, hpi, genotype)], file.path(outd, "source_data.csv"))
writeLines(capture.output(sessionInfo()), file.path(outd, "sessionInfo_12.txt"))
cat("height (cm):", h_cm, "\nDone:", ff, "\n")
