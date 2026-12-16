#!/usr/bin/env Rscript
###############################################################################
# 08_GO_enrichment / 13_batch_association_all_sets.R   (2026-12-14, VK: "test correlation between batch and GO terms ... like a
# suppl. table")
#
# Extends 10_batch_check_gene_sets.R (4-8 hand-picked sets) to every gene set tested by the GSEA (06_GSEA_fgsea.R):
# GO_TAIR, GO_STRING_Athal, GO_STRING_Vitis (propagated to GO.db ancestors) and KEGG_vvi, KEGG_ath, built exactly as in 06.
#
# 1) Per set: batch association of its genes. Gene-wise batch statistic = DESeq2 likelihood-ratio test of the batch term
#    (~ batch + condition vs ~ condition; DGEA_reanalysis/batch_term_gene_wise_LRT.csv, genes with non-NA adjusted p).
#    Reported: genes tested, fraction with batch FDR < 0.05 (set and all other genes), AUC = probability that a set gene has a
#    larger batch LRT statistic than another gene (Mann-Whitney U / (n1 n2); 0.5 = no association), one-sided Wilcoxon rank-sum
#    p (set > other genes; as in 10), BH within collection; batch_associated = BH < 0.05.
# 2) Per contrast x collection: Spearman correlation across tested sets between batch AUC and NES (Wald ranking), and between
#    batch AUC and |NES|: is the enrichment of a set related to its batch association?
# Outputs (results/batch_association/): set_batch_association.tsv, batch_vs_NES_correlation.csv
# Run from plant_immunity_Vitis/:  Rscript 08_GO_enrichment/scripts/13_batch_association_all_sets.R
###############################################################################
suppressPackageStartupMessages({ library(data.table); library(GO.db) })
outd <- "08_GO_enrichment/results/batch_association"; dir.create(outd, showWarnings = FALSE, recursive = TRUE)
annd <- "08_GO_enrichment/results/annotations"

lrt <- fread("02_Normalization_and_DGEA/DESeq2_classic/results/DGEA_reanalysis/batch_term_gene_wise_LRT.csv")[!is.na(padj)]
stopifnot(!anyDuplicated(lrt$gene))
# consistency with the Results / 10: ribosomal genes 193 of 273 with batch FDR < 0.05, 51% of the other genes (checked below)

## ---- collections, as in 06_GSEA_fgsea.R -----------------------------------------------------
anc <- as.list(GOBPANCESTOR)
go_sets <- function(src) {
  x <- fread(file.path(annd, sprintf("gene2GO_BP_%s.tsv", src)))
  x <- x[GO.ID %in% names(anc)]
  y <- x[, .(GO.ID = unique(c(GO.ID, unlist(anc[GO.ID], use.names = FALSE)))), by = gene][GO.ID != "all"]
  lapply(split(y$gene, y$GO.ID), unique) }
coll <- list(GO_TAIR = go_sets("TAIR_GAF"), GO_STRING_Athal = go_sets("STRING_Athal"), GO_STRING_Vitis = go_sets("STRING_Vitis"))
conv <- fread("06_PCNWA/string-db/results/26169genes_conversions_gene_protein_IDs.tsv")
al <- setnames(fread(cmd = "zcat 06_PCNWA/string-db/raw_data/29760.protein.aliases.v12.0.txt.gz", sep = "\t", quote = "",
                     header = FALSE, skip = 1), c("sid", "alias", "source"))
v2s <- unique(merge(conv[Uniprot_proteinID != "", .(gene = ENSMBL_geneID, up = Uniprot_proteinID)],
                    unique(al[source %in% c("UniProt_AC", "Uniprot"), .(sid, up = alias)]), by = "up"))
g2k_v <- unique(merge(v2s[, .(gene, sid)], unique(al[source == "KEGG_GENEID", .(sid, kegg_gene = alias)]), by = "sid")[, .(gene, kegg_gene)])
ids <- fread("data_files/26169genes_with_AthalHomologs_allIDs_exprPatterns_TAIR10ids.csv")
g2k_a <- ids[grepl("^AT[1-5CM]G[0-9]{5}$", toupper(locus_tag)), .(gene = PN40024_genotype_ENSMBL_ID, kegg_gene = toupper(locus_tag))]
kegg_sets <- function(org, g2k) {
  k <- fread(sprintf("08_GO_enrichment/results/KEGG/kegg_snapshot_%s.tsv", org), colClasses = list(character = c("kegg_gene", "pathway")))
  m <- unique(merge(g2k, k[, .(kegg_gene, pathway)], by = "kegg_gene", allow.cartesian = TRUE)[, .(pathway, gene)])
  lapply(split(m$gene, m$pathway), unique) }
coll$KEGG_vvi <- kegg_sets("vvi", g2k_v); coll$KEGG_ath <- kegg_sets("ath", g2k_a)

## ---- sets tested by the GSEA, with names ---------------------------------------------------------
gs <- fread("08_GO_enrichment/results/GSEA/GSEA_all.tsv.gz")
tested <- unique(gs[collection %in% names(coll), .(collection, pathway, term)])
stopifnot(!anyDuplicated(tested[, .(collection, pathway)]))

## ---- 1) per-set batch association (one rank vector; U from rank sums; p from wilcox.test as in 10) --------------
r_all <- rank(lrt$LRT_statistic); N <- nrow(lrt); sig <- lrt$padj < 0.05
res <- rbindlist(lapply(seq_len(nrow(tested)), function(i) {
  cl <- tested$collection[i]; p <- tested$pathway[i]
  inn <- lrt$gene %in% coll[[cl]][[p]]; n1 <- sum(inn); n2 <- N - n1
  U <- sum(r_all[inn]) - n1 * (n1 + 1) / 2
  data.table(collection = cl, set_ID = p, set_name = tested$term[i], n_genes_tested = n1, n_batch_FDR05 = sum(sig[inn]),
             frac_batch_set = mean(sig[inn]), frac_batch_other = mean(sig[!inn]), batch_AUC = U / (n1 * n2),
             batch_P = wilcox.test(lrt$LRT_statistic[inn], lrt$LRT_statistic[!inn], alternative = "greater")$p.value) }))
res[, batch_FDR := p.adjust(batch_P, "BH"), by = collection][, batch_associated := batch_FDR < 0.05]
rib <- res[collection == "KEGG_vvi" & grepl("03010$", set_ID)]
stopifnot(nrow(rib) == 1L, rib$n_batch_FDR05 == 193L, rib$n_genes_tested == 273L)   # matches the Results
fwrite(res[order(collection, batch_FDR)], file.path(outd, "set_batch_association.tsv"), sep = "\t")
print(res[, .(sets = .N, batch_associated = sum(batch_associated), pct = round(100 * mean(batch_associated), 1),
              median_AUC = round(median(batch_AUC), 3)), by = collection])

## ---- 2) correlation of batch association with enrichment, per contrast ------------------------------
m <- merge(gs[collection %in% names(coll), .(family, contrast, collection, set_ID = pathway, NES)], res[, .(collection, set_ID, batch_AUC)],
           by = c("collection", "set_ID"))
cor_t <- m[, {
  a <- suppressWarnings(cor.test(batch_AUC, NES, method = "spearman", exact = FALSE))
  b <- suppressWarnings(cor.test(batch_AUC, abs(NES), method = "spearman", exact = FALSE))
  .(n_sets = .N, rho_AUC_NES = unname(a$estimate), P_AUC_NES = a$p.value, rho_AUC_absNES = unname(b$estimate), P_AUC_absNES = b$p.value) },
  by = .(family, contrast, collection)]
cor_t[, `:=`(FDR_AUC_NES = p.adjust(P_AUC_NES, "BH"), FDR_AUC_absNES = p.adjust(P_AUC_absNES, "BH"))]
fwrite(cor_t[order(collection, family, contrast)], file.path(outd, "batch_vs_NES_correlation.csv"))
print(cor_t[collection == "GO_TAIR" & family == "vsSusc", .(contrast, n_sets, rho_NES = round(rho_AUC_NES, 2), FDR_NES = signif(FDR_AUC_NES, 2),
                                                             rho_absNES = round(rho_AUC_absNES, 2), FDR_absNES = signif(FDR_AUC_absNES, 2))])
writeLines(capture.output(sessionInfo()), file.path(outd, "sessionInfo_13.txt"))
