# 08_GO_enrichment / 10_batch_check_gene_sets.R   (2026-12-11)
# Are RNA-processing and PPR genes, like ribosomal genes (README: 193/277), associated with sequencing batch?
# Batch association per gene = DESeq2 likelihood-ratio test of the batch term (gene-wise LRT, BH; DGEA_reanalysis).
# Sets: KEGG vvi03010 Ribosome (as in README), GO:0006396 RNA processing (TAIR annotation propagated to ancestors, as in 06),
#       Pfam PPR families from STRING v12 Vitis (PF01535 PPR, PF13041 PPR_2, PF12854 PPR_1, PF13812 PPR_3).
# Added 2026-12-11: the headline sets of the GO/KEGG Results paragraph, for comparison.
# Output: fraction of set genes with batch FDR < 0.05 vs all other tested genes; Wilcoxon test of the LRT statistic.
# Run from plant_immunity_Vitis/:  Rscript 08_GO_enrichment/scripts/10_batch_check_gene_sets.R
suppressPackageStartupMessages({ library(data.table); library(GO.db) })
lrt <- fread("02_Normalization_and_DGEA/DESeq2_classic/results/DGEA_reanalysis/batch_term_gene_wise_LRT.csv")[!is.na(padj)]
anc <- as.list(GOBPANCESTOR)
x <- fread("08_GO_enrichment/results/annotations/gene2GO_BP_TAIR_GAF.tsv")[GO.ID %in% names(anc)]
y <- x[, .(GO.ID = unique(c(GO.ID, unlist(anc[GO.ID], use.names = FALSE)))), by = gene]
conv <- fread("06_PCNWA/string-db/results/26169genes_conversions_gene_protein_IDs.tsv")
al <- setnames(fread(cmd = "zcat 06_PCNWA/string-db/raw_data/29760.protein.aliases.v12.0.txt.gz", sep = "\t", quote = "",
                     header = FALSE, skip = 1), c("sid", "alias", "source"))
v2s <- unique(merge(conv[Uniprot_proteinID != "", .(gene = ENSMBL_geneID, up = Uniprot_proteinID)],
                    unique(al[source %in% c("UniProt_AC", "Uniprot"), .(sid, up = alias)]), by = "up"))
g2k <- unique(merge(v2s[, .(gene, sid)], unique(al[source == "KEGG_GENEID", .(sid, kegg_gene = alias)]), by = "sid")[, .(gene, kegg_gene)])
k <- fread("08_GO_enrichment/results/KEGG/kegg_snapshot_vvi.tsv", colClasses = list(character = c("kegg_gene", "pathway")))
tv <- fread(cmd = "zcat 06_PCNWA/string-db/raw_data/29760.protein.enrichment.terms.v12.0.txt.gz", sep = "\t", quote = "", header = FALSE, skip = 1)
setnames(tv, c("sid", "category", "term", "description"))
pf <- unique(merge(v2s[, .(gene, sid)], tv[category == "Protein Domains (Pfam)", .(sid, term)], by = "sid"))
sets <- list(Ribosome_KEGG_vvi03010 = unique(merge(g2k, k[grepl("03010$", pathway)], by = "kegg_gene")$gene),
             RNA_processing_GO0006396 = unique(y[GO.ID == "GO:0006396", gene]),
             PPR_Pfam = unique(pf[term %in% c("PF01535", "PF13041", "PF12854", "PF13812"), gene]),
             # headline sets of the Results (negative-logic check: are they batch-associated too?)
             Pos_reg_defense_GO0031349 = unique(y[GO.ID == "GO:0031349", gene]),
             Plant_HR_GO0009626 = unique(y[GO.ID == "GO:0009626", gene]),
             JA_biosynthesis_GO0009695 = unique(y[GO.ID == "GO:0009695", gene]),
             Cell_wall_org_GO0071555 = unique(y[GO.ID == "GO:0071555", gene]),
             Plant_pathogen_KEGG_vvi04626 = unique(merge(g2k, k[grepl("04626$", pathway)], by = "kegg_gene")$gene))
res <- rbindlist(lapply(names(sets), function(s) {
  inn <- lrt$gene %in% sets[[s]]
  data.table(set = s, n_tested = sum(inn), batch_FDR05 = sum(lrt$padj[inn] < 0.05), frac_set = mean(lrt$padj[inn] < 0.05),
             frac_other = mean(lrt$padj[!inn] < 0.05),
             wilcox_p = wilcox.test(lrt$LRT_statistic[inn], lrt$LRT_statistic[!inn], alternative = "greater")$p.value) }))
print(res)
fwrite(res, "08_GO_enrichment/results/batch_check_gene_sets.csv")
