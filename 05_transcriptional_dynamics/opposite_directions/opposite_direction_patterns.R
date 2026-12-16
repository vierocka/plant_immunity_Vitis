## Do opposite directions ("contradictions") or larger changes occur more in the pyramided lines? (VK hypothesis, 2026-12-08)
## DE codes: canonical DESeq2 (~batch + condition), each resistant genotype vs Susceptible at the same time point;
##   U/D = FDR < 0.05 and |apeglm log2FC| > 1 (up/down), E = otherwise; 3 letters = 0/6/24 hpi; 9,459 DE genes.
## A) flip over time within a genotype: both U and D in its own 3-letter code.
## B) opposite between genotypes at the same time point: one U, the other D.
##    Null: genes permuted independently within each column (keeps each column's U/D/E counts), 2,000 draws.
## C) size of change: Wilcoxon rank-sum of |apeglm log2FC| between genotypes per time point (genes DE in either genotype),
##    BH over all tests; for all DE genes and for biotic/defence genes.
## D) genes with the largest |log2FC| per genotype in the biotic/defence set.
## Gene sets: all DE; GO BP (TAIR GAF via closest Arabidopsis homolog, with GO.db offspring) defense response GO:0006952,
##   response to biotic stimulus GO:0009607, immune system process GO:0002376.
suppressMessages({library(data.table); library(GO.db)})
set.seed(42); od <- "05_transcriptional_dynamics/opposite_directions"
p <- fread("05_transcriptional_dynamics/canonical_DESeq2/tables/canonical_primary_DEG_pattern_codes.csv")
G <- c(Rpv12 = "Rpv12_pattern", `Rpv12+1` = "Rpv12_1_pattern", `Rpv12+1+3` = "Rpv12_1_3_pattern")
L <- do.call(cbind, lapply(G, function(cn) do.call(rbind, strsplit(p[[cn]], ""))))
colnames(L) <- paste(rep(names(G), each = 3), c(0, 6, 24), sep = "_"); rownames(L) <- p$gene
## check codes against the DESeq2 table
r <- fread("02_Normalization_and_DGEA/DESeq2_classic/results/DGEA_reanalysis/DESeq2_all_gene_results.csv")
r[, col := paste(genotype, timing, sep = "_")]
chk <- r[gene %in% rownames(L)][, code := fifelse(DE_primary, fifelse(log2FC_apeglm > 0, "U", "D"), "E")]
stopifnot(all(chk$code == L[cbind(chk$gene, chk$col)]))
go <- fread("08_GO_enrichment/results/annotations/gene2GO_BP_TAIR_GAF.tsv")
terms <- c(defense_response = "GO:0006952", response_to_biotic_stimulus = "GO:0009607", immune_system_process = "GO:0002376")
sets <- c(list(all_DE = rownames(L)), lapply(terms, function(t) {
  off <- c(t, get(t, GOBPOFFSPRING)); intersect(rownames(L), go[GO.ID %in% off, unique(gene)]) }))
cols3 <- function(g) paste(g, c(0, 6, 24), sep = "_")
flipA <- function(M, g) { x <- M[, cols3(g), drop = FALSE]; rowSums(x == "U") > 0 & rowSums(x == "D") > 0 }
oppB <- function(M, g1, g2) { a <- M[, cols3(g1), drop = FALSE]; b <- M[, cols3(g2), drop = FALSE]
  rowSums((a == "U" & b == "D") | (a == "D" & b == "U")) > 0 }
perm <- function(M) apply(M, 2, sample)
PR <- list(c("Rpv12", "Rpv12+1"), c("Rpv12", "Rpv12+1+3"), c("Rpv12+1", "Rpv12+1+3"))
AB <- rbindlist(lapply(names(sets), function(sn) {
  M <- L[sets[[sn]], , drop = FALSE]; out <- list()
  for (g in names(G)) { de <- sum(rowSums(M[, cols3(g), drop = FALSE] != "E") > 0)
    obs <- sum(flipA(M, g)); nul <- replicate(2000, sum(flipA(perm(M), g)))
    out[[length(out) + 1]] <- data.table(set = sn, n_genes = nrow(M), test = "A_flip_over_time", genotypes = g, denominator = de,
      observed = obs, pct = round(100 * obs / de, 2), expected_random = round(mean(nul), 1), p_more_than_random = mean(nul >= obs)) }
  for (pr in PR) { de <- sum(rowSums(M[, c(cols3(pr[1]), cols3(pr[2])), drop = FALSE] != "E") > 0)
    obs <- sum(oppB(M, pr[1], pr[2])); nul <- replicate(2000, sum(oppB(perm(M), pr[1], pr[2])))
    out[[length(out) + 1]] <- data.table(set = sn, n_genes = nrow(M), test = "B_opposite_between_genotypes",
      genotypes = paste(pr, collapse = " vs "), denominator = de, observed = obs, pct = round(100 * obs / de, 2),
      expected_random = round(mean(nul), 1), p_more_than_random = mean(nul >= obs)) }
  rbindlist(out) }))
fwrite(AB, file.path(od, "AB_opposite_direction_summary.csv"))
## C) rank-sum on |log2FC|
C <- rbindlist(lapply(names(sets), function(sn) rbindlist(lapply(c(0, 6, 24), function(t) rbindlist(lapply(PR, function(pr) {
  x <- r[gene %in% sets[[sn]] & timing == t]; w <- dcast(x, gene ~ genotype, value.var = c("log2FC_apeglm", "DE_primary"))
  k <- w[[paste0("DE_primary_", pr[1])]] | w[[paste0("DE_primary_", pr[2])]]
  a <- abs(w[k][[paste0("log2FC_apeglm_", pr[1])]]); b <- abs(w[k][[paste0("log2FC_apeglm_", pr[2])]])
  data.table(set = sn, time = t, comparison = paste(pr, collapse = " vs "), n = sum(k), median_abs_lfc_1 = median(a),
             median_abs_lfc_2 = median(b), p = wilcox.test(a, b, paired = TRUE)$p.value) }))))))
C[, FDR := p.adjust(p, "BH")]; fwrite(C, file.path(od, "C_ranksum_abs_log2FC.csv"))
## D) largest changes in the biotic/defence set
bio <- unique(unlist(sets[-1]))
an <- fread("data_files/26169genes_with_AthalHomologs_allIDs_exprPatterns_TAIR10ids.csv")
D <- r[gene %in% bio & DE_primary == TRUE][order(-abs(log2FC_apeglm))][, head(.SD, 15), by = genotype]
D <- merge(D[, .(genotype, timing, gene, log2FC_apeglm = round(log2FC_apeglm, 2), padj = signif(padj_zero_null, 2))],
           an[, .(gene = PN40024_genotype_ENSMBL_ID, Athal = Athal.common.NAme, homolog = substr(sub(" \\[Arab.*", "", Athaliana_TAIR10_homolog), 13, 70))],
           by = "gene")[order(genotype, -abs(log2FC_apeglm))]
pc <- setNames(p$combined_pattern, p$gene); D[, code := pc[gene]]
fwrite(D, file.path(od, "D_largest_changes_biotic_defence.csv"))
## gene list for A/B in the biotic/defence set
lst <- data.table(gene = bio, code = p[match(bio, p$gene), combined_pattern],
  flip_Rpv12 = flipA(L[bio, ], "Rpv12"), flip_Rpv12_1 = flipA(L[bio, ], "Rpv12+1"), flip_Rpv12_1_3 = flipA(L[bio, ], "Rpv12+1+3"),
  opp_12_vs_12.1 = oppB(L[bio, ], "Rpv12", "Rpv12+1"), opp_12_vs_12.1.3 = oppB(L[bio, ], "Rpv12", "Rpv12+1+3"),
  opp_12.1_vs_12.1.3 = oppB(L[bio, ], "Rpv12+1", "Rpv12+1+3"))
lst <- merge(lst, an[, .(gene = PN40024_genotype_ENSMBL_ID, Athal = Athal.common.NAme, homolog = sub(" \\[Arab.*", "", Athaliana_TAIR10_homolog))], by = "gene", all.x = TRUE)
fwrite(lst[flip_Rpv12 | flip_Rpv12_1 | flip_Rpv12_1_3 | opp_12_vs_12.1 | opp_12_vs_12.1.3 | opp_12.1_vs_12.1.3],
       file.path(od, "biotic_defence_genes_with_opposite_directions.csv"))
options(width = 220)
cat("set sizes:", paste(names(sets), lengths(sets), collapse = "; "), "\n"); print(AB)
print(C[, .(set, time, comparison, n, m1 = round(median_abs_lfc_1, 2), m2 = round(median_abs_lfc_2, 2), FDR = signif(FDR, 2))])
print(D[, .(genotype, timing, gene, log2FC_apeglm, Athal, homolog = substr(homolog, 1, 40), code)], nrows = 60)
