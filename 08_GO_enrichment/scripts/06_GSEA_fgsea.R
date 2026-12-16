#!/usr/bin/env Rscript
###############################################################################
# 08_GO_enrichment / 06_GSEA_fgsea.R   (2026-12-08)
#
# Ranked (threshold-free) gene set enrichment analysis next to the over-representation tests (02, 04, 05).
# All expressed/tested genes are used, ranked by the DESeq2 Wald statistic (signed z; model ~ batch + condition):
#   vsSusc (9 contrasts): statistic_zero_null from DESeq2_all_gene_results.csv;
#   RvsR   (9 contrasts, Table S11): the files hold no statistic column, so z = sign(log2FC_MLE) * qnorm(p/2, upper);
#          the same recovery reproduces statistic_zero_null of the vsSusc table to < 1e-13 (checked below).
#   Positive NES = set shifted towards higher expression in the resistant (vsSusc) / first-named (RvsR) genotype.
#   Groups I-VI have no ranking, so they are covered by ORA only.
# Ranking sensitivity (argument 2 = "lfc_fdr"): sign(apeglm log2FC) * -log10(BH FDR) from the same DESeq2 fit
#   (~ batch + condition); genes with NA FDR dropped; BH plateaus create ties (fgsea orders ties arbitrarily; seed 42).
#   Output to results/GSEA_lfc_fdr/. Both metrics come from the batch-modelled DESeq2 fit on raw counts; ComBat is not used.
# Collections (gene level, v4 genes):
#   GO_TAIR, GO_STRING_Athal, GO_STRING_Vitis : the gene -> GO BP maps of 01, propagated to all GO.db ancestors;
#   KEGG_vvi, KEGG_ath                        : KEGG snapshot of 05 (same gene maps as 05);
#   Pfam_STRING_Vitis                         : STRING v12 Vitis "Protein Domains (Pfam)" (e.g. NB-ARC, LRR families).
#   (STRING Reactome is not used: human-projected pathway names.)
# Test: fgsea 1.38 fgseaMultilevel (Korotkevich et al.), minSize 15, maxSize 500 (GSEA defaults of Subramanian et al.
#       2005; excludes very broad parent terms), eps = 0, seed 42; BH-FDR within each contrast x collection.
# ORA vs GSEA: for each contrast and GO source, ORA terms (02; classic FDR < 0.05, enriched) in the up/down sets are
#   matched to GSEA terms (padj < 0.05) with the same direction (up <-> NES > 0).
# Outputs (results/GSEA/): GSEA_all.tsv.gz (all tested sets), GSEA_FDR05.tsv (with leading-edge genes + names),
#   run_summary.csv, ORA_vs_GSEA_agreement.csv
# Run from plant_immunity_Vitis/:  Rscript 08_GO_enrichment/scripts/06_GSEA_fgsea.R [n_cores]
###############################################################################
suppressPackageStartupMessages({ library(data.table); library(fgsea); library(GO.db); library(BiocParallel) })
args <- commandArgs(trailingOnly = TRUE); ncore <- if (length(args)) as.integer(args[1]) else 6L
metric <- if (length(args) > 1) args[2] else "wald"     # "wald" (primary) | "lfc_fdr" (sensitivity, 2026-12-08)
stopifnot(metric %in% c("wald", "lfc_fdr"))
annd <- "08_GO_enrichment/results/annotations"; outd <- if (metric == "wald") "08_GO_enrichment/results/GSEA" else "08_GO_enrichment/results/GSEA_lfc_fdr"
dir.create(outd, recursive = TRUE, showWarnings = FALSE)
min_size <- 15L; max_size <- 500L; fdr_cut <- 0.05

## ---- rankings ------------------------------------------------------------------------
vs <- fread("02_Normalization_and_DGEA/DESeq2_classic/results/DGEA_reanalysis/DESeq2_all_gene_results.csv")
vs[, z_rec := sign(log2FC_MLE) * qnorm(pvalue_zero_null / 2, lower.tail = FALSE)]
stopifnot(vs[!is.na(z_rec), max(abs(z_rec - statistic_zero_null))] < 1e-10)
ranks <- list()
for (gt in c("Rpv12", "Rpv12+1", "Rpv12+1+3")) for (tp in c(0L, 6L, 24L)) {
  x <- vs[genotype == gt & timing == tp & !is.na(statistic_zero_null)]
  ranks[[sprintf("vsSusc|%s_vs_Susc_%dhpi", gt, tp)]] <- if (metric == "wald") setNames(x$statistic_zero_null, x$gene) else
    with(x[!is.na(padj_zero_null)], setNames(sign(log2FC_apeglm) * -log10(padj_zero_null), gene)) }
for (pr in c("Rpv12_vs_Rpv12+1", "Rpv12_vs_Rpv12+1+3", "Rpv12+1_vs_Rpv12+1+3")) for (tp in c(0L, 6L, 24L)) {
  x <- fread(sprintf("02_Normalization_and_DGEA/%s/DGEA_%s_%dhpi_deseq2_NB_BE_model.csv", pr, pr, tp))
  stopifnot(nrow(x) == 26169L, x[, all(pvalue > 0, na.rm = TRUE)])
  x <- x[!is.na(pvalue)]; z <- sign(x$log2FC_MLE) * qnorm(x$pvalue / 2, lower.tail = FALSE)
  ranks[[sprintf("RvsR|%s_%dhpi", pr, tp)]] <- if (metric == "wald") setNames(z, x$gene) else
    with(x[!is.na(FDR)], setNames(sign(log2FC_apeglm) * -log10(FDR), gene)) }
stopifnot(length(ranks) == 18L)
set.seed(42)
ranks <- lapply(ranks, function(r) { stopifnot(!anyNA(r), !anyDuplicated(names(r))); r })

## ---- collections -----------------------------------------------------------------------
anc <- as.list(GOBPANCESTOR)
go_sets <- function(src) {
  x <- fread(file.path(annd, sprintf("gene2GO_BP_%s.tsv", src)))
  x <- x[GO.ID %in% names(anc)]
  y <- x[, .(GO.ID = unique(c(GO.ID, unlist(anc[GO.ID], use.names = FALSE)))), by = gene][GO.ID != "all"]
  lapply(split(y$gene, y$GO.ID), unique) }
coll <- list(GO_TAIR = go_sets("TAIR_GAF"), GO_STRING_Athal = go_sets("STRING_Athal"), GO_STRING_Vitis = go_sets("STRING_Vitis"))
# KEGG (same maps as 05)
conv <- fread("06_PCNWA/string-db/results/26169genes_conversions_gene_protein_IDs.tsv")
al <- setnames(fread(cmd = "zcat 06_PCNWA/string-db/raw_data/29760.protein.aliases.v12.0.txt.gz", sep = "\t", quote = "",
                     header = FALSE, skip = 1), c("sid", "alias", "source"))
v2s <- unique(merge(conv[Uniprot_proteinID != "", .(gene = ENSMBL_geneID, up = Uniprot_proteinID)],
                    unique(al[source %in% c("UniProt_AC", "Uniprot"), .(sid, up = alias)]), by = "up"))
g2k_v <- unique(merge(v2s[, .(gene, sid)], unique(al[source == "KEGG_GENEID", .(sid, kegg_gene = alias)]), by = "sid")[, .(gene, kegg_gene)])
ids <- fread("data_files/26169genes_with_AthalHomologs_allIDs_exprPatterns_TAIR10ids.csv")
g2k_a <- ids[grepl("^AT[1-5CM]G[0-9]{5}$", toupper(locus_tag)), .(gene = PN40024_genotype_ENSMBL_ID, kegg_gene = toupper(locus_tag))]
kegg_names <- list()
kegg_sets <- function(org, g2k) {
  k <- fread(sprintf("08_GO_enrichment/results/KEGG/kegg_snapshot_%s.tsv", org), colClasses = list(character = c("kegg_gene", "pathway")))
  kegg_names[[org]] <<- unique(k[, .(pathway, name)])
  m <- unique(merge(g2k, k[, .(kegg_gene, pathway)], by = "kegg_gene", allow.cartesian = TRUE)[, .(pathway, gene)])
  lapply(split(m$gene, m$pathway), unique) }
coll$KEGG_vvi <- kegg_sets("vvi", g2k_v); coll$KEGG_ath <- kegg_sets("ath", g2k_a)
# Pfam from STRING Vitis
tv <- fread(cmd = "zcat 06_PCNWA/string-db/raw_data/29760.protein.enrichment.terms.v12.0.txt.gz", sep = "\t", quote = "", header = FALSE, skip = 1)
setnames(tv, c("sid", "category", "term", "description"))
pf <- unique(merge(v2s[, .(gene, sid)], tv[category == "Protein Domains (Pfam)", .(sid, term, description)], by = "sid"))
coll$Pfam_STRING_Vitis <- lapply(split(pf$gene, pf$term), unique)
nm_go <- function(i) { t <- Term(i); ifelse(is.na(t), i, t) }
desc <- c(setNames(unique(pf[, .(term, description)])$description, unique(pf[, .(term, description)])$term),
          setNames(kegg_names$vvi$name, kegg_names$vvi$pathway), setNames(kegg_names$ath$name, kegg_names$ath$pathway))
cat("collection sizes (sets of size 15-500 in the vsSusc Rpv12 0 hpi universe):\n")
print(sapply(coll, function(cl) { u <- names(ranks[[1]]); sum(vapply(cl, function(g) { n <- sum(g %in% u); n >= min_size && n <= max_size }, TRUE)) }))

## ---- fgsea -------------------------------------------------------------------------------
gnm <- setNames(ifelse(ids$Athal.common.NAme %in% c("", NA, "-"), ids$PN40024_genotype_ENSMBL_ID,
                       paste0(ids$PN40024_genotype_ENSMBL_ID, "(", ids$Athal.common.NAme, ")")), ids$PN40024_genotype_ENSMBL_ID)
jobs <- CJ(rk = names(ranks), cl = names(coll), sorted = FALSE)
res <- rbindlist(lapply(seq_len(nrow(jobs)), function(j) {
  rk <- jobs$rk[j]; cl <- jobs$cl[j]; set.seed(42)
  f <- suppressWarnings(fgseaMultilevel(coll[[cl]], ranks[[rk]], minSize = min_size, maxSize = max_size, eps = 0,
                                        BPPARAM = MulticoreParam(ncore)))
  f <- as.data.table(f)
  f[, `:=`(family = sub("\\|.*", "", rk), contrast = sub(".*\\|", "", rk), collection = cl,
           n_ranked = length(ranks[[rk]]),
           term = if (grepl("^GO", cl)) nm_go(pathway) else unname(desc[pathway]),
           leadingEdge_n = lengths(leadingEdge),
           leadingEdge = vapply(leadingEdge, function(g) paste(gnm[g], collapse = ";"), ""))]
  cat(sprintf("[%3d/%d] %-45s %-18s sets %4d  padj<0.05: %d\n", j, nrow(jobs), rk, cl, nrow(f), f[, sum(padj < fdr_cut, na.rm = TRUE)]))
  f }))
setcolorder(res, c("family", "contrast", "collection", "pathway", "term", "size", "NES", "ES", "pval", "padj", "log2err", "n_ranked", "leadingEdge_n", "leadingEdge"))
setorder(res, family, contrast, collection, pval)
fwrite(res[, !"leadingEdge"], file.path(outd, "GSEA_all.tsv.gz"), sep = "\t")
fwrite(res[padj < fdr_cut], file.path(outd, "GSEA_FDR05.tsv"), sep = "\t")
summ <- res[, .(sets_tested = .N, FDR05 = sum(padj < fdr_cut, na.rm = TRUE), FDR05_pos = sum(padj < fdr_cut & NES > 0, na.rm = TRUE),
                FDR05_neg = sum(padj < fdr_cut & NES < 0, na.rm = TRUE)), by = .(family, contrast, collection)]
fwrite(summ, file.path(outd, "run_summary.csv"))

## ---- ORA vs GSEA agreement (GO) -------------------------------------------------------------
ora <- fread("08_GO_enrichment/results/topGO/GO_BP_significant_all_runs.tsv")[family %in% c("vsSusc", "RvsR") & direction != "all" &
                                                                              classic_FDR < fdr_cut & n_DE > n_expected]
ora[, `:=`(sign = fifelse(direction %in% c("up", "up_in_first"), 1, -1),
           collection = c(TAIR_GAF = "GO_TAIR", STRING_Athal = "GO_STRING_Athal", STRING_Vitis = "GO_STRING_Vitis")[source])]
g <- res[grepl("^GO", collection), .(collection, contrast = contrast, GO.ID = pathway, size, NES, padj)]
m <- merge(ora[, .(collection, contrast = set, GO.ID, Term, n_annotated, sign)], g, by = c("collection", "contrast", "GO.ID"), all.x = TRUE)
m[, status := fifelse(is.na(NES), "not_tested_in_GSEA(size<15_or>500)",
               fifelse(padj < fdr_cut & sign(NES) == sign, "GSEA_same_direction",
               fifelse(padj < fdr_cut, "GSEA_opposite_direction", "GSEA_not_significant")))]
agree <- dcast(m[, .N, by = .(collection, status)], collection ~ status, value.var = "N", fill = 0)
fwrite(m, file.path(outd, "ORA_vs_GSEA_terms.tsv"), sep = "\t"); fwrite(agree, file.path(outd, "ORA_vs_GSEA_agreement.csv"))
print(agree)
print(dcast(summ, family + contrast ~ collection, value.var = "FDR05"))
writeLines(capture.output(sessionInfo()), file.path(outd, "sessionInfo_06.txt"))
