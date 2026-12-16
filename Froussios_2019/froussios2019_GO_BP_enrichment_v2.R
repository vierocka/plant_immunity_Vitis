#!/usr/bin/env Rscript
# GO Biological Process enrichment of DESeq2 DE genes, Exp A vs Exp B (Froussios 2019).
#
# v2 (2026-12-07): identical to froussios2019_GO_BP_enrichment.R except the GAF parsing, which now uses the shared
# parser ../08_GO_enrichment/scripts/tair_gaf_parser.R. v1 read GAF column 2 only and dropped the 47,548 rows from
# DB "TAIR" (locus:NNNN in column 2; mostly IBA). v2 also excludes ND evidence (root-term placeholder).
# Outputs carry the suffix _v2; v1 outputs are kept unchanged.
#
# Input : froussios2019_DESeq2_ExpA_vs_ExpB<sfx>_results.tsv  (froussios2019_DESeq2_ExpA_vs_ExpB.R)
#         TAIR GAF: ../../Froussios2019_batch_effect_series/pipeline_data/GO_annotation/tair.gaf.gz
# Output: froussios2019_GO_BP<sfx>_<set>.tsv for set = all_DE, up_in_A, up_in_B
#         froussios2019_DE_genes<sfx>_IDs.txt (DE gene IDs, At1g01010 style, one per line)
#
# DE genes  = padj < 0.05 and |apeglm-shrunk log2FC| >= 1 (the "call" column).
# Universe  = all genes tested by DESeq2 (non-NA padj) that carry >= 1 BP annotation.
# Annotation: TAIR GAF, aspect P, "NOT" qualifiers removed; topGO propagates to ancestors.
# Test      : topGO Fisher, "weight01" algorithm (accounts for GO graph structure;
#             p-values are not multiple-testing corrected by design, cut-off p < 0.01),
#             with the "classic" Fisher p and its BH-FDR reported alongside.
#
# Usage : Rscript froussios2019_GO_BP_enrichment_v2.R [suffix]   e.g. _noSample_6 (default)

suppressPackageStartupMessages({ library(data.table); library(topGO) })

args <- commandArgs(trailingOnly = TRUE)
sfx  <- if (length(args)) args[1] else "_noSample_6"
gaf  <- "../../Froussios2019_batch_effect_series/pipeline_data/GO_annotation/tair.gaf.gz"
p_cut <- 0.01; min_size <- 10

res <- fread(paste0("froussios2019_DESeq2_ExpA_vs_ExpB", sfx, "_results.tsv"))
res <- res[!is.na(padj)]

# ---- GAF -> gene2GO (BP; shared fixed parser) -------------------------------
source("../08_GO_enrichment/scripts/tair_gaf_parser.R")
g <- read_tair_gaf_bp(gaf, "../06_PCNWA/string-db/raw_data/3702.protein.aliases.v12.0.txt.gz")
setnames(g, "agi", "gene")
gene2GO <- split(g$GO.ID, g$gene)
cat(sprintf("GAF: %d BP annotations on %d genes\n", nrow(g), length(gene2GO)))

universe <- intersect(res$Geneid, names(gene2GO))
cat(sprintf("Universe: %d tested genes, %d with BP annotation\n", nrow(res), length(universe)))

sets <- list(all_DE  = res[call != "not significant", Geneid],
             up_in_A = res[call == "up in A", Geneid],
             up_in_B = res[call == "up in B", Geneid])

run_go <- function(de, name) {
  gl <- factor(as.integer(universe %in% de), levels = 0:1); names(gl) <- universe
  tg <- suppressMessages(new("topGOdata", ontology = "BP", allGenes = gl,
                             annot = annFUN.gene2GO, gene2GO = gene2GO, nodeSize = min_size))
  w <- suppressMessages(runTest(tg, algorithm = "weight01", statistic = "fisher"))
  c <- suppressMessages(runTest(tg, algorithm = "classic",  statistic = "fisher"))
  n <- length(score(w))
  tab <- as.data.table(GenTable(tg, weight01 = w, classic = c, orderBy = "weight01",
                                topNodes = n, numChar = 200))
  tab[, weight01 := as.numeric(sub("<", "", weight01))]
  tab[, classic  := as.numeric(sub("<", "", classic))]
  tab[, classic_FDR := p.adjust(score(c)[GO.ID], "BH")]
  tab[, fold := round(Significant / Expected, 2)]
  # DE genes annotated (incl. via descendants) to each term
  sig_terms <- tab[weight01 < p_cut, GO.ID]
  gt <- genesInTerm(tg, sig_terms)
  tab[weight01 < p_cut, DE_genes := vapply(GO.ID, function(t)
        paste(sort(intersect(gt[[t]], de)), collapse = ","), "")]
  setnames(tab, c("Annotated", "Significant", "Expected"), c("n_annotated", "n_DE", "n_expected"))
  fwrite(tab, sprintf("froussios2019_GO_BP%s_%s_v2.tsv", sfx, name), sep = "\t")
  cat(sprintf("\n== %s: %d DE genes (%d in universe) -> %d BP terms with weight01 p < %g\n",
              name, length(de), sum(universe %in% de), length(sig_terms), p_cut))
  print(tab[weight01 < p_cut, .(GO.ID, Term, n_annotated, n_DE, fold,
                                weight01 = signif(weight01, 2), classic_FDR = signif(classic_FDR, 2))],
        nrows = 200, class = FALSE)
  invisible(tab)
}
out <- Map(run_go, sets, names(sets))

# ---- DE gene IDs, At1g01010 style, one per line ----------------------------
fmt <- function(x) sub("^AT([1-5CM])G", "At\\1g", x)
ids <- fmt(sort(sets$all_DE))
writeLines(ids, sprintf("froussios2019_DE_genes%s_IDs_v2.txt", sfx))
cat(sprintf("\nWrote %d DE gene IDs to froussios2019_DE_genes%s_IDs_v2.txt\n", length(ids), sfx))
