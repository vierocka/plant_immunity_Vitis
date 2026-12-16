# SUPERSEDED 2026-12-14 by 13_batch_association_all_sets.R (all sets, BH within collection); kept for the record.
# 2026-12-14: batch association of the GO terms plotted by 12_figure_GSEA_dotplot.R (same gene-wise batch LRT and test as 10_batch_check_gene_sets.R). Run from plant_immunity_Vitis/.
suppressPackageStartupMessages({ library(data.table); library(GO.db) })
lrt <- fread("02_Normalization_and_DGEA/DESeq2_classic/results/DGEA_reanalysis/batch_term_gene_wise_LRT.csv")[!is.na(padj)]
anc <- as.list(GOBPANCESTOR)
g <- fread("08_GO_enrichment/results/annotations/gene2GO_BP_TAIR_GAF.tsv")[GO.ID %in% names(anc)]
g <- g[, .(GO.ID = unique(c(GO.ID, unlist(anc[GO.ID], use.names = FALSE)))), by = gene][GO.ID != "all"]
s <- fread("08_GO_enrichment/results/figure_GSEA_dotplot/source_data.csv")[, .(panel = panel[1]), by = .(pathway, term)]
k <- fread("08_GO_enrichment/results/KEGG/kegg_snapshot_vvi.tsv", colClasses = list(character = c("kegg_gene", "pathway")))
gcol <- intersect(names(lrt), c("gene", "Gene", "gene_id"))[1]
out <- rbindlist(lapply(seq_len(nrow(s)), function(i) {
  inn <- lrt[[gcol]] %in% g[GO.ID == s$pathway[i], gene]
  data.table(panel = s$panel[i], term = s$term[i], n = sum(inn), frac_batch = round(mean(lrt$padj[inn] < 0.05), 2),
             wilcox_p = wilcox.test(lrt$LRT_statistic[inn], lrt$LRT_statistic[!inn], alternative = "greater")$p.value) }))   # BH on unrounded p (2026-12-14)
cat("all other genes: frac_batch =", round(mean(lrt$padj < 0.05), 2), "\n")
options(width = 200); out[, BH := signif(p.adjust(wilcox_p, "BH"), 2)][, wilcox_p := signif(wilcox_p, 2)]; print(as.data.frame(out[order(panel, wilcox_p)]), right = FALSE)
