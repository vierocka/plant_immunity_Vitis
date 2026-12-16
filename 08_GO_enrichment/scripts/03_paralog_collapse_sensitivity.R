#!/usr/bin/env Rscript
###############################################################################
# 08_GO_enrichment / 03_paralog_collapse_sensitivity.R   (2026-12-07)
#
# Question: are GO results inflated because several v4 genes (tandem paralogs, split gene models) share one
# annotation unit (one Arabidopsis homolog, or one STRING Vitis protein) and therefore identical GO terms?
# Sensitivity: collapse genes to annotation units and repeat the topGO test at unit level.
#   unit = AGI (TAIR_GAF, STRING_Athal) or STRING protein (STRING_Vitis); genes without unit are dropped.
#   unit universe = units with >= 1 universe gene; unit "DE" = units with >= 1 DE gene of the set.
# Gene sets, test and settings: identical to 02_topGO_enrichment.R (the gene-set block is evaluated verbatim
# from that script). Compared per run: number of enriched terms (classic FDR < 0.05; weight01 < 0.01) at gene vs
# unit level, and for each gene-level FDR < 0.05 term whether it stays at FDR < 0.05 at unit level.
# Outputs (results/paralog_check/): unit_multiplicity.csv, run_comparison.csv, term_retention.tsv,
#                                   full_unit/<source>__<family>__<set>__<dir>.tsv
# Run from plant_immunity_Vitis/:  Rscript 08_GO_enrichment/scripts/03_paralog_collapse_sensitivity.R [n_cores]
###############################################################################
suppressPackageStartupMessages({ library(data.table); library(topGO); library(parallel) })
args  <- commandArgs(trailingOnly = TRUE)
ncore <- if (length(args)) as.integer(args[1]) else 6L
annd  <- "08_GO_enrichment/results/annotations"; gdir <- "08_GO_enrichment/results/topGO"
outd  <- "08_GO_enrichment/results/paralog_check"
dir.create(file.path(outd, "full_unit"), recursive = TRUE, showWarnings = FALSE)
node_size <- 10L; min_set <- 10L; fdr_cut <- 0.05; w_cut <- 0.01

## gene sets: evaluate the block of 02_topGO_enrichment.R verbatim (between its "gene sets" and "topGO" markers)
src <- readLines("08_GO_enrichment/scripts/02_topGO_enrichment.R")
a <- grep("^## ---- gene sets", src); b <- grep("^## ---- topGO", src); stopifnot(length(a) == 1, length(b) == 1)
outd_keep <- outd; outd <- tempdir()        # the block writes gene_groups_identical_pattern.csv to outd
eval(parse(text = src[(a + 1):(b - 1)])); outd <- outd_keep
stopifnot(length(sets) == 63L)

## gene -> unit maps
ids <- fread("data_files/26169genes_with_AthalHomologs_allIDs_exprPatterns_TAIR10ids.csv")
ids[, agi := toupper(trimws(locus_tag))]; ids[!grepl("^AT[1-5CM]G[0-9]{5}$", agi), agi := NA_character_]
g2agi <- ids[!is.na(agi), setNames(agi, PN40024_genotype_ENSMBL_ID)]
conv <- fread("06_PCNWA/string-db/results/26169genes_conversions_gene_protein_IDs.tsv")
al <- setnames(fread(cmd = "zcat 06_PCNWA/string-db/raw_data/29760.protein.aliases.v12.0.txt.gz", sep = "\t", quote = "",
                     header = FALSE, skip = 1), c("sid", "alias", "source"))
v2s <- unique(merge(conv[Uniprot_proteinID != "", .(gene = ENSMBL_geneID, up = Uniprot_proteinID)],
                    unique(al[source %in% c("UniProt_AC", "Uniprot"), .(sid, up = alias)]), by = "up"))
stopifnot(!anyDuplicated(v2s$gene)); g2sid <- setNames(v2s$sid, v2s$gene)
sources <- c("TAIR_GAF", "STRING_Athal", "STRING_Vitis")
unit_of <- list(TAIR_GAF = g2agi, STRING_Athal = g2agi, STRING_Vitis = g2sid)
u2go <- lapply(setNames(sources, sources), function(s) {
  x <- fread(file.path(annd, sprintf("gene2GO_BP_%s.tsv", s))); x[, unit := unit_of[[s]][gene]]
  x <- unique(x[!is.na(unit), .(unit, GO.ID)]); lapply(split(x$GO.ID, x$unit), unique) })

## multiplicity: how many annotated v4 genes share a unit (all genes, and the 9,459 DEGs)
mult <- rbindlist(lapply(sources, function(s) {
  ann_genes <- unique(fread(file.path(annd, sprintf("gene2GO_BP_%s.tsv", s)))$gene)
  rbindlist(lapply(list(all_expressed = ann_genes, DEGs = intersect(ann_genes, de_all)), function(gs) {
    u <- unit_of[[s]][gs]; tb <- table(u)
    data.table(source = s, genes = length(gs), units = length(tb), genes_per_unit_mean = round(length(gs) / length(tb), 3),
               units_with_2plus_genes = sum(tb >= 2), genes_in_shared_units = sum(tb[tb >= 2]), max_genes_per_unit = max(tb)) }),
    idcol = "gene_set") }))
print(mult); fwrite(mult, file.path(outd, "unit_multiplicity.csv"))

## unit-level topGO
run_unit <- function(s, st) {
  um <- unit_of[[s]]; U <- intersect(unique(na.omit(um[st$uni])), names(u2go[[s]])); D <- intersect(unique(na.omit(um[st$de])), U)
  base <- data.table(source = s, family = st$family, set = st$set, direction = st$dir,
                     n_units_DE = length(D), n_units_universe = length(U))
  if (length(D) < min_set) return(base[, `:=`(n_FDR05_unit = NA_integer_, n_w01_unit = NA_integer_)])
  gl <- factor(as.integer(U %in% D), levels = 0:1); names(gl) <- U
  tg <- suppressMessages(new("topGOdata", ontology = "BP", allGenes = gl, annot = annFUN.gene2GO,
                             gene2GO = u2go[[s]][U], nodeSize = node_size))
  rw <- suppressMessages(runTest(tg, algorithm = "weight01", statistic = "fisher"))
  rc <- suppressMessages(runTest(tg, algorithm = "classic",  statistic = "fisher"))
  pc <- score(rc); ts <- termStat(tg, names(pc))
  tab <- data.table(GO.ID = names(pc), classic = pc, weight01 = score(rw)[names(pc)], classic_FDR = p.adjust(pc, "BH"),
                    n_annotated = ts$Annotated, n_DE = ts$Significant, n_expected = round(ts$Expected, 2))
  tab[, fold := round(n_DE / n_expected, 2)]
  fwrite(cbind(base, tab), file.path(outd, "full_unit", sprintf("%s__%s__%s__%s.tsv", s, st$family, st$set, st$dir)), sep = "\t")
  base[, `:=`(n_FDR05_unit = tab[, sum(classic_FDR < fdr_cut & n_DE > n_expected)],
              n_w01_unit = tab[, sum(weight01 < w_cut & n_DE > n_expected)])]
}
jobs <- CJ(s = sources, i = seq_along(sets))
cat(sprintf("%d unit-level runs on %d cores\n", nrow(jobs), ncore))
res <- mclapply(seq_len(nrow(jobs)), function(j) run_unit(jobs$s[j], sets[[jobs$i[j]]]), mc.cores = ncore, mc.preschedule = FALSE)
bad <- which(vapply(res, inherits, TRUE, "try-error")); if (length(bad)) stop(res[[bad[1]]])
ures <- rbindlist(res)

## compare with gene level
gsum <- fread(file.path(gdir, "run_summary.csv"))
cmpr <- merge(gsum[, .(source, family, set, direction, n_set_annotated, n_universe_annotated, n_FDR05_gene = n_FDR05, n_w01_gene = n_w01)],
              ures, by = c("source", "family", "set", "direction"))
cmpr[, `:=`(pct_FDR05_kept_count = round(100 * n_FDR05_unit / pmax(n_FDR05_gene, 1)))]
retain <- rbindlist(lapply(seq_len(nrow(cmpr)), function(i) { r <- cmpr[i]
  g <- fread(file.path(gdir, "full", sprintf("%s__%s__%s__%s.tsv", r$source, r$family, r$set, r$direction)))[classic_FDR < fdr_cut & n_DE > n_expected]
  if (!nrow(g)) return(NULL)
  uf <- file.path(outd, "full_unit", sprintf("%s__%s__%s__%s.tsv", r$source, r$family, r$set, r$direction))
  u <- if (file.exists(uf)) fread(uf)[, .(GO.ID, FDR_unit = classic_FDR, fold_unit = fold, n_DE_unit = n_DE)] else data.table(GO.ID = character())
  x <- merge(g[, .(source, family, set, direction, GO.ID, Term, n_DE_gene = n_DE, fold_gene = fold, FDR_gene = classic_FDR)], u, by = "GO.ID", all.x = TRUE)
  x[, retained := !is.na(FDR_unit) & FDR_unit < fdr_cut & fold_unit > 1] }))
cmpr <- merge(cmpr, retain[, .(terms_gene_FDR05 = .N, terms_retained_unit_FDR05 = sum(retained)), by = .(source, family, set, direction)],
              by = c("source", "family", "set", "direction"), all.x = TRUE)
cmpr[, pct_terms_retained := round(100 * terms_retained_unit_FDR05 / terms_gene_FDR05, 1)]
fwrite(cmpr, file.path(outd, "run_comparison.csv")); fwrite(retain, file.path(outd, "term_retention.tsv"), sep = "\t")
print(cmpr[, .(source, family, set, direction, n_FDR05_gene, n_FDR05_unit, pct_terms_retained)], nrows = 300)
cat("\nOverall share of gene-level FDR<0.05 terms retained at unit level, by source:\n")
print(retain[, .(terms = .N, retained = sum(retained), pct = round(100 * mean(retained), 1)), by = source])
key <- c("defense response", "response to other organism", "cell wall organization", "photosynthesis, light harvesting in photosystem I",
         "carbohydrate metabolic process", "cell cycle", "DNA replication")
cat("\nRetention of key terms (n runs with gene-level FDR<0.05 / retained):\n")
print(retain[Term %in% key, .(runs = .N, retained = sum(retained)), by = .(Term, source)][order(Term, source)])
writeLines(capture.output(sessionInfo()), file.path(outd, "sessionInfo_03.txt"))
