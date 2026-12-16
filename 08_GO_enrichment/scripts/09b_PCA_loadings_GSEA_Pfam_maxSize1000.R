#!/usr/bin/env Rscript
###############################################################################
# 08_GO_enrichment / 09b_PCA_loadings_GSEA_Pfam_maxSize1000.R   (2026-12-10; VK request)
#
# Same as 09_PCA_loadings_GSEA.R (PCA, ranking, collections and fgsea call are evaluated from that script), but for the
# Pfam (STRING Vitis) collection only and with maxSize = 1000 instead of the GSEA default 500, so that large domain
# families such as NB-ARC (PF00931; 569 genes in the 26,169-gene universe) are tested. Deviation from the default is
# deliberate (VK, 2026-12-10); all other settings unchanged (minSize 15, eps 0, seed 42, BH-FDR within PC x collection).
# Outputs: results/GSEA_PCA_loadings/Pfam_maxSize1000/ (GSEA_all.tsv.gz, GSEA_FDR05.tsv, run_summary.csv, sessionInfo_09.txt)
# Run from plant_immunity_Vitis/:  Rscript 08_GO_enrichment/scripts/09b_PCA_loadings_GSEA_Pfam_maxSize1000.R [n_cores]
###############################################################################
src09 <- readLines("08_GO_enrichment/scripts/09_PCA_loadings_GSEA.R")   # not "src": 09 overwrites src
f09 <- grep("^## ---- fgsea \\(same call as 06\\)", src09); stopifnot(length(f09) == 1)
eval(parse(text = src09[1:(f09 - 1)]))                         # PCA + ranks + collections (identical to 09)
outd <- "08_GO_enrichment/results/GSEA_PCA_loadings/Pfam_maxSize1000"; dir.create(outd, recursive = TRUE, showWarnings = FALSE)
max_size <- 1000L
coll <- coll["Pfam_STRING_Vitis"]
sz <- lengths(lapply(coll$Pfam_STRING_Vitis, intersect, names(ranks[[1]])))
cat("Pfam sets with 15-500 genes:", sum(sz >= 15 & sz <= 500), "| 501-1000:", sum(sz > 500 & sz <= 1000), "| >1000:", sum(sz > 1000), "\n")
print(sort(sz[sz > 500], decreasing = TRUE))
eval(parse(text = src09[f09:length(src09)]))                      # same fgsea call and outputs as 09
cat("\nNB-ARC (PF00931):\n"); print(res[pathway == "PF00931", .(PC, size, NES, pval, padj, leadingEdge_n)])
