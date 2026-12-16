#!/usr/bin/env Rscript
###############################################################################
# WGCNA_pattern_agreement.R (2026-12-08): does high co-expression (mean pairwise r, 36 samples) mean the same
# expression PATTERN? Per gene set: (1) mean pairwise r, all 36 samples; (2) the same after removing the
# genotype means (within-genotype centring -> shared time/plant response only); (3) the same without sample
# Rpv12.1.3.6.C; (4) among DE genes of the set, % of gene pairs with the identical 9-letter DE pattern code
# (U/D/E for 3 resistant genotypes x 0/6/24 hpi vs susceptible; canonical_primary_DEG_pattern_codes.csv);
# (5) % of pairs with the identical pattern within each genotype separately (mean over genotypes where both are DE).
# Sets: WGCNA turquoise/blue/brown top100, top500, whole module; hub-anchored modules (500 random modules, median).
# Output: 06_PCNWA/WGCNA/results/WGCNA_hubs_power8_protected/pattern_agreement.csv
###############################################################################
suppressPackageStartupMessages(library(data.table)); set.seed(42)
d <- "06_PCNWA/WGCNA/results/WGCNA_hubs_power8_protected"
x <- fread("data_files/Rlogs_ComBat_protected.csv"); X <- as.matrix(x[, -1]); rownames(X) <- x[[1]]
meta <- fread("data_files/sample_metadata.csv")[match(colnames(X), sample_id)]
Xw <- X; for (g in unique(meta$genotype)) { s <- meta$genotype == g; Xw[, s] <- X[, s] - rowMeans(X[, s]) }
Xo <- X[, colnames(X) != "Rpv12.1.3.6.C"]
pc <- fread("05_transcriptional_dynamics/canonical_DESeq2/tables/canonical_primary_DEG_pattern_codes.csv")
P <- setNames(paste(pc$Rpv12_pattern, pc$Rpv12_1_pattern, pc$Rpv12_1_3_pattern), pc$gene)
P3 <- as.matrix(pc[, .(Rpv12_pattern, Rpv12_1_pattern, Rpv12_1_3_pattern)]); rownames(P3) <- pc$gene
mpr <- function(M, g) { if (length(g) > 800) g <- sample(g, 800); r <- cor(t(M[g, ])); mean(r[upper.tri(r)]) }
pat <- function(g) { g <- intersect(g, names(P)); if (length(g) > 800) g <- sample(g, 800); if (length(g) < 2) return(c(NA, NA, length(g)))
  same <- outer(P[g], P[g], "=="); w <- sapply(1:3, function(k) { v <- P3[g, k]; ok <- v != "EEE"; if (sum(ok) < 2) return(NA)
    s <- outer(v[ok], v[ok], "=="); mean(s[upper.tri(s)]) })
  c(100 * mean(same[upper.tri(same)]), 100 * mean(w, na.rm = TRUE), length(g)) }
row <- function(lab, g) { p <- pat(g); data.table(set = lab, n_genes = length(g), r_all36 = mpr(X, g), r_within_genotype = mpr(Xw, g),
  r_without_outlier = mpr(Xo, g), n_DE = p[3], pct_pairs_identical_9letter = p[1], pct_pairs_identical_within_genotype = p[2]) }
mm <- fread(file.path(d, "module_membership_kME_kWithin.csv"))
res <- rbindlist(lapply(c("turquoise", "blue", "brown"), function(m) { z <- mm[module == m][order(kME_rank)]
  rbind(row(paste(m, "top100"), z$gene[1:100]), row(paste(m, "top500"), z$gene[1:500]), row(paste(m, "whole"), z$gene)) }))
# hub-anchored modules (same rule as WGCNA_hubs_traits_coherence.R)
de <- fread("02_Normalization_and_DGEA/DESeq2_classic/results/DE_deseq2_NB_BE_model_9459genes.csv", header = FALSE)[[1]]
rcut <- fread("06_PCNWA/combat_protected/results/GCNA_rebuild_9459panel_FDR_datadriven_rcutoff/r_cutoff_derivation.csv")$r_cutoff_top0.5pct
Ra <- cor(t(X[de, ]), t(X)); part <- lapply(seq_along(de), function(i) setdiff(colnames(Ra)[Ra[i, ] >= rcut], de[i]))
keep <- which(lengths(part) >= 3); stopifnot(length(keep) == 7299L); rm(Ra)
ha <- rbindlist(lapply(sample(keep, 500), function(i) row("hub-anchored", part[[i]])))
res <- rbind(res, ha[, c(.(set = "hub-anchored (median of 500 modules)"), lapply(.SD, median, na.rm = TRUE)), .SDcols = -"set"])
num <- names(res)[sapply(res, is.numeric)]; res[, (num) := lapply(.SD, round, 3), .SDcols = num]
fwrite(res, file.path(d, "pattern_agreement.csv")); print(res)
