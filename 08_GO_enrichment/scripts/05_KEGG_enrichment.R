#!/usr/bin/env Rscript
###############################################################################
# 08_GO_enrichment / 05_KEGG_enrichment.R   (2026-12-07)
#
# KEGG pathway over-representation of the same 63 gene sets as 02_topGO_enrichment.R, two annotation routes:
#   vvi : native grapevine KEGG. v4 gene -> UniProt -> STRING v12 protein -> NCBI GeneID (STRING alias "KEGG_GENEID")
#         -> KEGG vvi gene -> pathway (KEGGREST::keggLink("pathway", "vvi")).
#   ath : closest Arabidopsis homolog (AGI) -> KEGG ath pathway.
# Test: clusterProfiler::enricher (one-sided hypergeometric, BH-FDR), minGSSize 10, maxGSSize 500 (package defaults),
#       universe = the set's universe genes with >= 1 pathway in that route; all pathways kept (pvalueCutoff = 1).
# Levels: "gene" (v4 genes; primary, as in 02) and "unit" (genes collapsed to KEGG gene / AGI; paralog sensitivity,
#         as in 03). Global/overview maps (map011xx/012xx) are flagged (overview_map = TRUE), not removed.
# KEGG link tables and pathway names are snapshotted to results/KEGG/kegg_snapshot_<org>.tsv with the query date.
# Outputs (results/KEGG/): KEGG_enrichment_all_sets.tsv (all tested), KEGG_significant_FDR05.tsv, run_summary.csv
# Run from plant_immunity_Vitis/:  Rscript 08_GO_enrichment/scripts/05_KEGG_enrichment.R
###############################################################################
suppressPackageStartupMessages({ library(data.table); library(KEGGREST); library(clusterProfiler) })
outd <- "08_GO_enrichment/results/KEGG"; dir.create(outd, recursive = TRUE, showWarnings = FALSE)

src <- readLines("08_GO_enrichment/scripts/02_topGO_enrichment.R")
a <- grep("^## ---- gene sets", src); b <- grep("^## ---- topGO", src); stopifnot(length(a) == 1, length(b) == 1)
outd_keep <- outd; outd <- tempdir(); eval(parse(text = src[(a + 1):(b - 1)])); outd <- outd_keep
stopifnot(length(sets) == 63L)

## ---- KEGG snapshots (query once, reuse if present) ---------------------------------
snap <- function(org) {
  f <- file.path(outd, sprintf("kegg_snapshot_%s.tsv", org))
  if (!file.exists(f)) {
    lk <- keggLink("pathway", org); nmz <- keggList("pathway", org)
    x <- data.table(kegg_gene = sub(paste0("^", org, ":"), "", names(lk)), pathway = sub("^path:", "", lk))
    pn <- data.table(pathway = sub("^path:", "", names(nmz)), name = sub(" - Vitis vinifera.*| - Arabidopsis thaliana.*", "", nmz))
    x <- merge(x, pn, by = "pathway", all.x = TRUE)
    x[, queried := format(Sys.Date())]; fwrite(x, f, sep = "\t") }
  fread(f, colClasses = list(character = c("kegg_gene", "pathway")))
}
kv <- snap("vvi"); ka <- snap("ath")
cat(sprintf("KEGG snapshot: vvi %d links / %d pathways; ath %d links / %d pathways (queried %s)\n",
            nrow(kv), uniqueN(kv$pathway), nrow(ka), uniqueN(ka$pathway), kv$queried[1]))
stopifnot(!anyNA(kv$name), !anyNA(ka$name))

## ---- gene -> KEGG gene maps -------------------------------------------------------
conv <- fread("06_PCNWA/string-db/results/26169genes_conversions_gene_protein_IDs.tsv")
al <- setnames(fread(cmd = "zcat 06_PCNWA/string-db/raw_data/29760.protein.aliases.v12.0.txt.gz", sep = "\t", quote = "",
                     header = FALSE, skip = 1), c("sid", "alias", "source"))
v2s <- unique(merge(conv[Uniprot_proteinID != "", .(gene = ENSMBL_geneID, up = Uniprot_proteinID)],
                    unique(al[source %in% c("UniProt_AC", "Uniprot"), .(sid, up = alias)]), by = "up"))
s2k <- unique(al[source == "KEGG_GENEID", .(sid, kegg_gene = alias)])
g2k_v <- unique(merge(v2s[, .(gene, sid)], s2k, by = "sid")[, .(gene, kegg_gene)])
cat(sprintf("vvi route: %d v4 genes -> %d KEGG genes; genes with >1 KEGG gene: %d\n", uniqueN(g2k_v$gene),
            uniqueN(g2k_v$kegg_gene), g2k_v[, .N, by = gene][N > 1, .N]))
ids <- fread("data_files/26169genes_with_AthalHomologs_allIDs_exprPatterns_TAIR10ids.csv")
g2k_a <- ids[grepl("^AT[1-5CM]G[0-9]{5}$", toupper(locus_tag)), .(gene = PN40024_genotype_ENSMBL_ID, kegg_gene = toupper(locus_tag))]
routes <- list(vvi = list(map = g2k_v, kegg = kv), ath = list(map = g2k_a, kegg = ka))

## ---- enrichment ------------------------------------------------------------------------
run <- function(rt, level, s) {
  R <- routes[[rt]]
  t2g <- if (level == "gene") unique(merge(R$map, R$kegg[, .(kegg_gene, pathway)], by = "kegg_gene", allow.cartesian = TRUE)[, .(pathway, id = gene)])
         else unique(R$kegg[, .(pathway, id = kegg_gene)])
  to_ids <- function(g) if (level == "gene") intersect(g, R$map$gene) else unique(R$map[gene %in% g, kegg_gene])
  U <- intersect(to_ids(s$uni), t2g$id); D <- intersect(to_ids(s$de), U)
  base <- data.table(route = rt, level = level, family = s$family, set = s$set, direction = s$dir,
                     n_query = length(D), n_universe = length(U))
  if (length(D) < 10) return(list(sum = base[, n_FDR05 := NA_integer_], tab = NULL))
  e <- enricher(D, universe = U, TERM2GENE = as.data.frame(t2g), pvalueCutoff = 1, qvalueCutoff = 1,
                pAdjustMethod = "BH", minGSSize = 10, maxGSSize = 500)
  tab <- if (is.null(e)) data.table() else as.data.table(e@result)
  if (nrow(tab)) {
    tab <- merge(tab, unique(R$kegg[, .(ID = pathway, pathway_name = name)]), by = "ID", all.x = TRUE)
    num <- as.integer(sub("^[a-z]+", "", tab$ID))
    tab[, overview_map := num >= 1100 & num < 1300]
    tab[, fold := round((Count / length(D)) / (as.numeric(sub("/.*", "", BgRatio)) / length(U)), 2)]
    setorder(tab, pvalue) }
  list(sum = base[, n_FDR05 := if (nrow(tab)) tab[, sum(p.adjust < 0.05)] else 0L],
       tab = if (nrow(tab)) cbind(base, tab[, .(ID, pathway_name, overview_map, GeneRatio, BgRatio, Count, fold, pvalue, p.adjust, geneID)]) else NULL)
}
jobs <- CJ(rt = names(routes), level = c("gene", "unit"), i = seq_along(sets))
res <- lapply(seq_len(nrow(jobs)), function(j) run(jobs$rt[j], jobs$level[j], sets[[jobs$i[j]]]))
summ <- rbindlist(lapply(res, `[[`, "sum")); tab <- rbindlist(lapply(res, `[[`, "tab"), fill = TRUE)
fwrite(tab, file.path(outd, "KEGG_enrichment_all_sets.tsv"), sep = "\t")
fwrite(tab[p.adjust < 0.05], file.path(outd, "KEGG_significant_FDR05.tsv"), sep = "\t")
fwrite(summ, file.path(outd, "run_summary.csv"))
print(dcast(summ, family + set + direction ~ route + level, value.var = "n_FDR05"), nrows = 100)
writeLines(capture.output(sessionInfo()), file.path(outd, "sessionInfo_05.txt"))
