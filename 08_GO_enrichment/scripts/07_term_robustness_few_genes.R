#!/usr/bin/env Rscript
###############################################################################
# 08_GO_enrichment / 07_term_robustness_few_genes.R   (2026-12-08)
#
# Are significant terms carried by only one or two genes?
# ORA (topGO runs of 02; GO BP, three sources):
#   - Jackknife in the spirit of the EASE score (Hosack et al. 2003, DAVID): the one-sided Fisher p of every tested term
#     is recomputed with 1 and with 2 of the term's DE genes removed from the term's DE count (list size and universe
#     unchanged), then BH-adjusted across all terms of the run (as the original classic FDR).
#     Check: the unmodified recomputation must reproduce topGO's classic p.
#   - Distinct annotation units behind a term: DE genes of the term collapsed to their Arabidopsis homolog
#     (TAIR_GAF, STRING_Athal) or STRING protein (STRING_Vitis); paralogs of one homolog count once.
#   - robust_ORA = FDR < 0.05 after removing 2 genes AND >= 3 distinct units.
# GSEA (fgsea runs of 06):
#   - leading-edge size; leave-top-k-out: the k (1, 2) leading-edge genes with the largest |Wald z| are removed from
#     the set, the set is re-tested with fgseaMultilevel (same ranks, seed, size limits) and the new p replaces the
#     original in the run's p-vector before BH. robust_GSEA = FDR < 0.05 after removing 2 AND leading edge >= 3.
# Outputs (results/robustness/): ORA_term_robustness.tsv.gz, ORA_significant_terms_robustness.tsv,
#   GSEA_term_robustness.tsv, summary_by_run.csv
# Run from plant_immunity_Vitis/ after 02 and 06:  Rscript 08_GO_enrichment/scripts/07_term_robustness_few_genes.R
###############################################################################
suppressPackageStartupMessages({ library(data.table); library(fgsea); library(GO.db); library(BiocParallel) })
gd <- "08_GO_enrichment/results"; outd <- file.path(gd, "robustness"); dir.create(outd, showWarnings = FALSE)
fdr_cut <- 0.05

## ---- ORA jackknife over all tested terms of every run --------------------------------------
fis <- function(a, K, n, N) phyper(a - 1, K, N - K, n, lower.tail = FALSE)   # P(X >= a), one-sided Fisher
files <- list.files(file.path(gd, "topGO", "full"), full.names = TRUE)
stopifnot(length(files) == 189L)
ora <- rbindlist(lapply(files, function(f) {
  x <- fread(f)
  x[, `:=`(p0 = fis(n_DE, n_annotated, n_set_annotated, n_universe_annotated),
           p_j1 = fis(pmax(n_DE - 1, 0), n_annotated, n_set_annotated, n_universe_annotated),
           p_j2 = fis(pmax(n_DE - 2, 0), n_annotated, n_set_annotated, n_universe_annotated))]
  x[, `:=`(FDR0 = p.adjust(p0, "BH"), FDR_j1 = p.adjust(p_j1, "BH"), FDR_j2 = p.adjust(p_j2, "BH"))]
  x }))
chk <- ora[classic > 1e-30, max(abs(log10(p0) - log10(classic)))]
cat(sprintf("Recomputed Fisher p vs topGO classic: max |log10 diff| = %.2g (p > 1e-30)\n", chk))
stopifnot(chk < 0.01)
fwrite(ora[, .(source, family, set, direction, GO.ID, Term, n_annotated, n_DE, n_expected, fold, classic, classic_FDR, weight01,
               p_j1, FDR_j1, p_j2, FDR_j2)], file.path(outd, "ORA_term_robustness.tsv.gz"), sep = "\t")

## distinct units for significant terms (DE gene list from 02's significant table)
sig <- fread(file.path(gd, "topGO", "GO_BP_significant_all_runs.tsv"))[classic_FDR < fdr_cut & n_DE > n_expected]
ids <- fread("data_files/26169genes_with_AthalHomologs_allIDs_exprPatterns_TAIR10ids.csv")
g2agi <- setNames(toupper(ids$locus_tag), ids$PN40024_genotype_ENSMBL_ID)
g2s <- fread(file.path(gd, "STRING_API", "gene_to_STRING_protein.tsv"))[, setNames(string_id, gene)]
sig[, genes := strsplit(gsub("\\([^)]*\\)", "", DE_genes), ";")]
sig[, n_units := mapply(function(g, s) uniqueN(if (s == "STRING_Vitis") g2s[g] else g2agi[g]), genes, source)]
sig <- merge(sig[, .(source, family, set, direction, GO.ID, Term, n_annotated, n_DE, n_units, fold, classic_FDR, weight01)],
             ora[, .(source, family, set, direction, GO.ID, FDR_j1, FDR_j2)], by = c("source", "family", "set", "direction", "GO.ID"))
sig[, `:=`(robust_jackknife2 = FDR_j2 < fdr_cut, robust_units3 = n_units >= 3)]
sig[, robust_ORA := robust_jackknife2 & robust_units3]
fwrite(sig, file.path(outd, "ORA_significant_terms_robustness.tsv"), sep = "\t")
cat("\nORA significant terms (classic FDR < 0.05):\n")
print(sig[, .(terms = .N, n_DE_le2 = sum(n_DE <= 2), units_le2 = sum(n_units <= 2), lost_jack1 = sum(FDR_j1 >= fdr_cut),
              lost_jack2 = sum(FDR_j2 >= fdr_cut), robust = sum(robust_ORA), pct_robust = round(100 * mean(robust_ORA), 1)), by = source])

## ---- GSEA leave-top-k-out ------------------------------------------------------------------------
gs_all <- fread(file.path(gd, "GSEA", "GSEA_all.tsv.gz"))
gs_sig <- fread(file.path(gd, "GSEA", "GSEA_FDR05.tsv"))
# rebuild ranks and collections exactly as 06 (evaluate its blocks verbatim)
src <- readLines("08_GO_enrichment/scripts/06_GSEA_fgsea.R")
a <- grep("^## ---- rankings", src); b <- grep("^## ---- fgsea", src); stopifnot(length(a) == 1, length(b) == 1)
outd_keep <- outd; ncore <- 6L; min_size <- 15L; max_size <- 500L; annd <- file.path(gd, "annotations")
eval(parse(text = src[(a + 1):(b - 1)])); outd <- outd_keep
gs_sig[, le := strsplit(gsub("\\([^)]*\\)", "", leadingEdge), ";")]
rob <- rbindlist(lapply(split(gs_sig, by = c("family", "contrast", "collection")), function(d) {
  rk <- ranks[[paste(d$family[1], d$contrast[1], sep = "|")]]; cl <- coll[[d$collection[1]]]
  allp <- gs_all[family == d$family[1] & contrast == d$contrast[1] & collection == d$collection[1], setNames(pval, pathway)]
  out <- copy(d[, .(family, contrast, collection, pathway, term, size, NES, padj, leadingEdge_n)])
  for (k in 1:2) {
    mod <- setNames(lapply(seq_len(nrow(d)), function(i) { le <- d$le[[i]]; drop <- le[order(-abs(rk[le]))][seq_len(min(k, length(le)))]
      setdiff(cl[[d$pathway[i]]], drop) }), d$pathway)
    set.seed(42)
    f <- as.data.table(suppressWarnings(fgseaMultilevel(mod, rk, minSize = 1, maxSize = 1e5, eps = 0)))
    p <- allp; p[f$pathway] <- f$pval
    out[, (paste0("NES_drop", k)) := f$NES[match(pathway, f$pathway)]]
    out[, (paste0("FDR_drop", k)) := p.adjust(p, "BH")[pathway]] }
  out }))
rob[, robust_GSEA := FDR_drop2 < fdr_cut & sign(NES_drop2) == sign(NES) & leadingEdge_n >= 3]
fwrite(rob, file.path(outd, "GSEA_term_robustness.tsv"), sep = "\t")
cat("\nGSEA sets with padj < 0.05:\n")
print(rob[, .(sets = .N, LE_le2 = sum(leadingEdge_n <= 2), lost_drop1 = sum(FDR_drop1 >= fdr_cut), lost_drop2 = sum(FDR_drop2 >= fdr_cut),
              robust = sum(robust_GSEA), pct_robust = round(100 * mean(robust_GSEA), 1)), by = collection])
summ <- merge(sig[, .(ORA_terms = .N, ORA_robust = sum(robust_ORA)), by = .(source, family, set, direction)],
              rob[, .(GSEA_sets = .N, GSEA_robust = sum(robust_GSEA)), by = .(collection, family, set = contrast)], by = c("family", "set"),
              all = TRUE, allow.cartesian = TRUE)
fwrite(summ, file.path(outd, "summary_by_run.csv"))
writeLines(capture.output(sessionInfo()), file.path(outd, "sessionInfo_07.txt"))
