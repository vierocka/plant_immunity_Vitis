#!/usr/bin/env Rscript
###############################################################################
# 08_GO_enrichment / 02_topGO_enrichment.R   (2026-12-07; BMC revision, Reviewer 2 major point on GO/KEGG)
#
# GO Biological Process over-representation of DEG sets, for each of the three annotations built by
# 01_build_GO_annotations.R (TAIR_GAF, STRING_Athal, STRING_Vitis).
#
# Gene sets (DE = canonical call: BH FDR < 0.05 and |apeglm log2FC| > 1, model ~ batch + condition):
#   vsSusc : resistant genotype vs susceptible at 0, 6, 24 hpi (9 contrasts; DESeq2_all_gene_results.csv);
#            direction all / up (higher in resistant) / down.
#   RvsR   : direct contrasts between resistant genotypes (Table S11; 3 pairs x 3 time points = 9 contrasts;
#            02_Normalization_and_DGEA/Rpv12*_vs_Rpv12*/); up = higher in the FIRST-named genotype.
#   group  : genotype-sharing groups I-IV, Va-Vc, VI (identical-pattern rule of the 2026-10-15 grouping fix,
#            re-derived here from the DESeq2 calls; totals checked against the manuscript).
# Universe : genes with a non-NA adjusted p-value in the contrast (groups: in any vsSusc contrast), restricted by
#            topGO to genes with >= 1 BP annotation in the source used.
# Test     : topGO 2.64 (Alexa et al. 2006), Fisher exact test, nodeSize = 10 (terms with < 10 annotated universe
#            genes dropped); "weight01" algorithm (GO-graph decorrelation; p not multiplicity-adjusted, authors'
#            guidance) and "classic" with Benjamini-Hochberg FDR across all tested terms of that run.
#            Same settings as the earlier Froussios/Chitarrini GO scripts.
#            Reported terms: classic FDR < 0.05 OR weight01 p < 0.01 (both columns kept, filter as needed).
# Sets with < 10 annotated DE genes are skipped.
#
# Outputs (results/topGO/):
#   full/<source>__<family>__<set>__<dir>.tsv   all tested terms of each run
#   GO_BP_significant_all_runs.tsv              reported terms of all runs (long table, with DE gene IDs + names)
#   run_summary.csv                             per run: set sizes, annotated sizes, n terms passing each filter
#   cross_source_agreement.csv                  per set: terms (classic FDR < 0.05) found by 1, 2 or 3 sources
# Run from plant_immunity_Vitis/:  Rscript 08_GO_enrichment/scripts/02_topGO_enrichment.R [n_cores]
###############################################################################
suppressPackageStartupMessages({ library(data.table); library(topGO); library(parallel) })
args  <- commandArgs(trailingOnly = TRUE)
ncore <- if (length(args)) as.integer(args[1]) else 6L
annd  <- "08_GO_enrichment/results/annotations"
outd  <- "08_GO_enrichment/results/topGO"
dir.create(file.path(outd, "full"), recursive = TRUE, showWarnings = FALSE)
node_size <- 10L; min_set <- 10L; fdr_cut <- 0.05; w_cut <- 0.01

## ---- annotations -----------------------------------------------------------------
sources <- c("TAIR_GAF", "STRING_Athal", "STRING_Vitis")
g2go <- lapply(setNames(sources, sources), function(s) {
  x <- fread(file.path(annd, sprintf("gene2GO_BP_%s.tsv", s))); lapply(split(x$GO.ID, x$gene), unique) })
ids <- fread("data_files/26169genes_with_AthalHomologs_allIDs_exprPatterns_TAIR10ids.csv")
nm  <- setNames(ifelse(ids$Athal.common.NAme %in% c("", NA, "-"), ids$PN40024_genotype_ENSMBL_ID,
                       paste0(ids$PN40024_genotype_ENSMBL_ID, "(", ids$Athal.common.NAme, ")")), ids$PN40024_genotype_ENSMBL_ID)

## ---- gene sets -------------------------------------------------------------------
sets <- list()   # each: family, set, dir, de, universe
add <- function(fam, set, d, de, uni) sets[[length(sets) + 1]] <<- list(family = fam, set = set, dir = d, de = de, uni = uni)

vs <- fread("02_Normalization_and_DGEA/DESeq2_classic/results/DGEA_reanalysis/DESeq2_all_gene_results.csv")
exp_n <- c("Rpv12|0" = 4124L, "Rpv12|6" = 1503L, "Rpv12|24" = 2693L, "Rpv12+1|0" = 3159L, "Rpv12+1|6" = 1522L,
           "Rpv12+1|24" = 2392L, "Rpv12+1+3|0" = 2957L, "Rpv12+1+3|6" = 3877L, "Rpv12+1+3|24" = 3433L)  # METADATA file
for (k in names(exp_n)) {
  gt <- sub("\\|.*", "", k); tp <- as.integer(sub(".*\\|", "", k)); x <- vs[genotype == gt & timing == tp]
  stopifnot(nrow(x) == 26169L, x[, sum(DE_primary)] == exp_n[[k]],
            x[DE_primary == TRUE, all(padj_zero_null < 0.05 & abs(log2FC_apeglm) > 1)])
  uni <- x[!is.na(padj_zero_null), gene]; lab <- sprintf("%s_vs_Susc_%shpi", gt, tp)
  add("vsSusc", lab, "all",  x[DE_primary == TRUE, gene], uni)
  add("vsSusc", lab, "up",   x[DE_primary == TRUE & log2FC_apeglm > 0, gene], uni)
  add("vsSusc", lab, "down", x[DE_primary == TRUE & log2FC_apeglm < 0, gene], uni)
}
uni_any <- vs[!is.na(padj_zero_null), unique(gene)]
de_all  <- vs[DE_primary == TRUE, unique(gene)]
stopifnot(length(de_all) == 9459L)

rr_exp <- c("Rpv12_vs_Rpv12+1|0" = 2554L, "Rpv12_vs_Rpv12+1|6" = 1113L, "Rpv12_vs_Rpv12+1|24" = 2049L,
            "Rpv12_vs_Rpv12+1+3|0" = 6285L, "Rpv12_vs_Rpv12+1+3|6" = 817L, "Rpv12_vs_Rpv12+1+3|24" = 4203L,
            "Rpv12+1_vs_Rpv12+1+3|0" = 6150L, "Rpv12+1_vs_Rpv12+1+3|6" = 2013L, "Rpv12+1_vs_Rpv12+1+3|24" = 2271L)
for (k in names(rr_exp)) {   # counts = DGEA_reanalysis/resistant_pairwise_DE_summary.csv
  pr <- sub("\\|.*", "", k); tp <- sub(".*\\|", "", k)
  x <- fread(sprintf("02_Normalization_and_DGEA/%s/DGEA_%s_%shpi_deseq2_NB_BE_model.csv", pr, pr, tp))
  stopifnot(nrow(x) == 26169L, x[, sum(DE_primary)] == rr_exp[[k]],
            x[DE_primary == TRUE, all(FDR < 0.05 & abs(log2FC_apeglm) > 1)])
  uni <- x[!is.na(FDR), gene]; lab <- sprintf("%s_%shpi", pr, tp)
  add("RvsR", lab, "all",          x[DE_primary == TRUE, gene], uni)
  add("RvsR", lab, "up_in_first",  x[DE_primary == TRUE & log2FC_apeglm > 0, gene], uni)
  add("RvsR", lab, "up_in_second", x[DE_primary == TRUE & log2FC_apeglm < 0, gene], uni)
}

# groups: identical-pattern rule (05_transcriptional_dynamics/.../DEGs_counts_global_tests_current_data.R, 2026-10-15)
pat <- dcast(vs[, .(gene, genotype, timing, code = fifelse(DE_primary & log2FC_apeglm > 0, "U",
                                                    fifelse(DE_primary & log2FC_apeglm < 0, "D", "E")))],
             gene + genotype ~ timing, value.var = "code")
pat[, p := paste0(`0`, `6`, `24`)]
P <- dcast(pat, gene ~ genotype, value.var = "p")[, .(gene, P1 = Rpv12, P2 = `Rpv12+1`, P3 = `Rpv12+1+3`)]
P <- P[!(P1 == "EEE" & P2 == "EEE" & P3 == "EEE")]
grp_of <- function(a, b, c) { v <- c(a, b, c); act <- which(v != "EEE")
  if (length(act) == 1) return(c("Va", "Vb", "Vc")[act])
  if (length(unique(v[act])) != 1) return("VI")
  c("1.2.3" = "I", "1.2" = "II", "2.3" = "III", "1.3" = "IV")[[paste(act, collapse = ".")]] }
P[, group := mapply(grp_of, P1, P2, P3)]
gtot <- P[, .N, by = group][order(group)]
stopifnot(nrow(P) == 9459L,
          identical(setNames(gtot$N, gtot$group)[c("I", "II", "III", "IV", "Va", "Vb", "Vc", "VI")],
                    c(I = 338L, II = 471L, III = 182L, IV = 254L, Va = 1487L, Vb = 1030L, Vc = 1476L, VI = 4221L)))
fwrite(P, file.path(outd, "gene_groups_identical_pattern.csv"))
for (gname in c("I", "II", "III", "IV", "Va", "Vb", "Vc", "VI")) add("group", paste0("Group_", gname), "all", P[group == gname, gene], uni_any)
add("allDE", "all_9459_DEGs", "all", de_all, uni_any)

## ---- topGO ---------------------------------------------------------------------------
run_one <- function(src, s) {
  ann <- g2go[[src]]; U <- intersect(s$uni, names(ann)); de <- intersect(s$de, U)
  base <- data.table(source = src, family = s$family, set = s$set, direction = s$dir, n_set = length(s$de),
                     n_set_annotated = length(de), n_universe = length(s$uni), n_universe_annotated = length(U))
  if (length(de) < min_set) return(list(summary = base[, `:=`(n_terms_tested = NA_integer_, n_FDR05 = NA_integer_,
                                                               n_w01 = NA_integer_, skipped = TRUE)], sig = NULL))
  gl <- factor(as.integer(U %in% de), levels = 0:1); names(gl) <- U
  tg <- suppressMessages(new("topGOdata", ontology = "BP", allGenes = gl, annot = annFUN.gene2GO,
                             gene2GO = ann[U], nodeSize = node_size))
  rw <- suppressMessages(runTest(tg, algorithm = "weight01", statistic = "fisher"))
  rc <- suppressMessages(runTest(tg, algorithm = "classic",  statistic = "fisher"))
  pc <- score(rc); pw <- score(rw)[names(pc)]
  tab <- data.table(GO.ID = names(pc), classic = pc, weight01 = pw, classic_FDR = p.adjust(pc, "BH"))
  ts <- termStat(tg, tab$GO.ID)
  tab[, `:=`(Term = Term(GO.ID), n_annotated = ts$Annotated, n_DE = ts$Significant,
             n_expected = round(ts$Expected, 2), fold = round(ts$Significant / ts$Expected, 2))]
  setorder(tab, classic)
  fwrite(cbind(base, tab), file.path(outd, "full", sprintf("%s__%s__%s__%s.tsv", src, s$family, s$set, s$dir)), sep = "\t")
  sig <- tab[(classic_FDR < fdr_cut | weight01 < w_cut) & n_DE > n_expected]
  if (nrow(sig)) { gt <- genesInTerm(tg, sig$GO.ID)
    sig[, DE_genes := vapply(GO.ID, function(t) paste(nm[sort(intersect(gt[[t]], de))], collapse = ";"), "")] }
  list(summary = base[, `:=`(n_terms_tested = nrow(tab), n_FDR05 = tab[, sum(classic_FDR < fdr_cut & n_DE > n_expected)],
                             n_w01 = tab[, sum(weight01 < w_cut & n_DE > n_expected)], skipped = FALSE)],
       sig = if (nrow(sig)) cbind(base, sig) else NULL)
}
jobs <- CJ(src = sources, i = seq_along(sets))
cat(sprintf("%d sets x %d sources = %d runs on %d cores\n", length(sets), length(sources), nrow(jobs), ncore))
res <- mclapply(seq_len(nrow(jobs)), function(j) run_one(jobs$src[j], sets[[jobs$i[j]]]), mc.cores = ncore,
                mc.preschedule = FALSE)
bad <- which(vapply(res, inherits, TRUE, "try-error")); if (length(bad)) stop("failed runs: ", paste(bad, collapse = ","), "\n", res[[bad[1]]])
summ <- rbindlist(lapply(res, `[[`, "summary")); sig <- rbindlist(lapply(res, `[[`, "sig"), fill = TRUE)
fwrite(summ, file.path(outd, "run_summary.csv"))
fwrite(sig,  file.path(outd, "GO_BP_significant_all_runs.tsv"), sep = "\t")

## ---- cross-source agreement (classic FDR < 0.05, enriched) -------------------------------
f <- sig[classic_FDR < fdr_cut & n_DE > n_expected, .(n_sources = uniqueN(source), sources = paste(sort(unique(source)), collapse = "+")),
         by = .(family, set, direction, GO.ID, Term)]
agree <- f[, .(terms_any = .N, terms_1src = sum(n_sources == 1), terms_2src = sum(n_sources == 2), terms_3src = sum(n_sources == 3)),
           by = .(family, set, direction)]
fwrite(agree, file.path(outd, "cross_source_agreement.csv"))
fwrite(f, file.path(outd, "GO_BP_FDR05_terms_by_source_count.tsv"), sep = "\t")
print(summ[, .(source, family, set, direction, n_set, n_set_annotated, n_FDR05, n_w01)], nrows = 300)
writeLines(capture.output(sessionInfo()), file.path(outd, "sessionInfo_02.txt"))
