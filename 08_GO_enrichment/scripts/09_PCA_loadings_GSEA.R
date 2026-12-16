#!/usr/bin/env Rscript
###############################################################################
# 08_GO_enrichment / 09_PCA_loadings_GSEA.R   (2026-12-10; BMC revision, R1.9 / R2.M3 "PCA over-interpreted"; VK request)
#
# Ranked (threshold-free) enrichment of the principal components shown in Figure 2C/D, replacing the top-50-gene
# over-representation test (top-50 genes = 6.5% / 21.2% / 14.3% / 13.3% of PC1-PC4).
# PCA: recomputed exactly as in 02_Normalization_and_DGEA/DESeq2_classic/scripts/PCA_protected_ComBat.R
#      (data_files/Rlogs_ComBat_protected.csv, 26,169 genes x 36 libraries, prcomp(center = TRUE, scale. = FALSE));
#      checked against the saved loadings (02_Normalization_and_DGEA/PCA_protected_ComBat_full_gene_loadings_PC1-6.csv).
# Ranking: all 26,169 genes by their signed loading on PC1-PC4. The sign of a PC is arbitrary: NES > 0 = set genes have
#      positive loadings = higher expression in the libraries with high scores on that PC (reported per PC below).
# Collections and test: identical to 06_GSEA_fgsea.R (block evaluated verbatim): GO BP (TAIR GAF, STRING Athal, STRING Vitis;
#      propagated to ancestors), KEGG vvi/ath, Pfam (STRING Vitis); fgseaMultilevel, minSize 15, maxSize 500, eps 0, seed 42;
#      BH-FDR within each PC x collection.
# Outputs (results/GSEA_PCA_loadings/): GSEA_all.tsv.gz, GSEA_FDR05.tsv (leading-edge genes + names), run_summary.csv,
#      PC_high_low_libraries.csv (mean score per genotype x time, to read the direction)
# Run from plant_immunity_Vitis/:  Rscript 08_GO_enrichment/scripts/09_PCA_loadings_GSEA.R [n_cores]
###############################################################################
suppressPackageStartupMessages({ library(data.table); library(fgsea); library(GO.db); library(AnnotationDbi); library(BiocParallel) })
args <- commandArgs(trailingOnly = TRUE); ncore <- if (length(args)) as.integer(args[1]) else 6L
annd <- "08_GO_enrichment/results/annotations"; outd <- "08_GO_enrichment/results/GSEA_PCA_loadings"
dir.create(outd, recursive = TRUE, showWarnings = FALSE)
min_size <- 15L; max_size <- 500L; fdr_cut <- 0.05

## ---- PCA (as in PCA_protected_ComBat.R) ----------------------------------------------
tab <- fread("data_files/Rlogs_ComBat_protected.csv"); mat <- as.matrix(tab[, -1]); rownames(mat) <- tab[[1]]
stopifnot(nrow(mat) == 26169L, ncol(mat) == 36L)
pca <- prcomp(t(mat), center = TRUE, scale. = FALSE)
ve <- 100 * pca$sdev^2 / sum(pca$sdev^2); cat("variance explained PC1-4 (%):", round(ve[1:4], 1), "\n")
saved <- fread("02_Normalization_and_DGEA/PCA_protected_ComBat_full_gene_loadings_PC1-6.csv")
for (i in 1:4) { r <- cor(pca$rotation[saved$gene, i], saved[[paste0("PC", i)]]); cat(sprintf("PC%d loadings vs saved: r = %.6f\n", i, r))
  stopifnot(abs(r) > 0.999999); if (r < 0) { pca$rotation[, i] <- -pca$rotation[, i]; pca$x[, i] <- -pca$x[, i] } }   # keep the saved (figure) sign
md <- fread("data_files/sample_metadata.csv"); sc <- data.table(sample_id = rownames(pca$x), pca$x[, 1:4])
sc <- merge(md, sc, by = "sample_id")
hl <- sc[, lapply(.SD, function(v) round(mean(v), 1)), by = .(genotype, time), .SDcols = paste0("PC", 1:4)][order(genotype, time)]
fwrite(hl, file.path(outd, "PC_high_low_libraries.csv")); print(hl)
ranks <- lapply(setNames(1:4, paste0("PCA|PC", 1:4)), function(i) sort(pca$rotation[, i], decreasing = TRUE))
stopifnot(all(lengths(ranks) == 26169L))

## ---- collections: block of 06_GSEA_fgsea.R evaluated verbatim -------------------------------
src <- readLines("08_GO_enrichment/scripts/06_GSEA_fgsea.R")
a <- grep("^## ---- collections", src); b <- grep("^## ---- fgsea", src); stopifnot(length(a) == 1, length(b) == 1)
eval(parse(text = src[(a + 1):(b - 1)]))

## ---- fgsea (same call as 06) --------------------------------------------------------------------
gnm <- setNames(ifelse(ids$Athal.common.NAme %in% c("", NA, "-"), ids$PN40024_genotype_ENSMBL_ID,
                       paste0(ids$PN40024_genotype_ENSMBL_ID, "(", ids$Athal.common.NAme, ")")), ids$PN40024_genotype_ENSMBL_ID)
jobs <- CJ(rk = names(ranks), cl = names(coll), sorted = FALSE)
res <- rbindlist(lapply(seq_len(nrow(jobs)), function(j) {
  rk <- jobs$rk[j]; cl <- jobs$cl[j]; set.seed(42)
  f <- as.data.table(suppressWarnings(fgseaMultilevel(coll[[cl]], ranks[[rk]], minSize = min_size, maxSize = max_size, eps = 0,
                                                      BPPARAM = MulticoreParam(ncore))))
  f[, `:=`(PC = sub(".*\\|", "", rk), collection = cl, n_ranked = length(ranks[[rk]]),
           term = if (grepl("^GO", cl)) nm_go(pathway) else unname(desc[pathway]),
           leadingEdge_n = lengths(leadingEdge), leadingEdge = vapply(leadingEdge, function(g) paste(gnm[g], collapse = ";"), ""))]
  cat(sprintf("[%2d/%d] %-8s %-18s sets %4d  padj<0.05: %d (NES>0 %d)\n", j, nrow(jobs), rk, cl, nrow(f),
              f[, sum(padj < fdr_cut, na.rm = TRUE)], f[, sum(padj < fdr_cut & NES > 0, na.rm = TRUE)]))
  f }))
setcolorder(res, c("PC", "collection", "pathway", "term", "size", "NES", "ES", "pval", "padj", "log2err", "n_ranked", "leadingEdge_n", "leadingEdge"))
setorder(res, PC, collection, pval)
fwrite(res[, !"leadingEdge"], file.path(outd, "GSEA_all.tsv.gz"), sep = "\t")
fwrite(res[padj < fdr_cut], file.path(outd, "GSEA_FDR05.tsv"), sep = "\t")
summ <- res[, .(sets_tested = .N, FDR05 = sum(padj < fdr_cut, na.rm = TRUE), FDR05_pos = sum(padj < fdr_cut & NES > 0, na.rm = TRUE),
                FDR05_neg = sum(padj < fdr_cut & NES < 0, na.rm = TRUE)), by = .(PC, collection)]
fwrite(summ, file.path(outd, "run_summary.csv")); print(dcast(summ, PC ~ collection, value.var = "FDR05"))
writeLines(capture.output(sessionInfo()), file.path(outd, "sessionInfo_09.txt"))
