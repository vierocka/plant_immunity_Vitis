#!/usr/bin/env Rscript
###############################################################################
# WGCNA_hubs_traits_coherence.R  (2026-12-08; BMC revision, Reviewer 2: "WGCNA analysis to find the hub genes")
#
# Uses the manuscript's WGCNA modules (Additional file 15 / Figure S7D): protected-ComBat rlog, signed network,
# power 8, blockwiseModules(minModuleSize 30, mergeCutHeight 0.25, maxBlockSize 5000) ->
# 06_PCNWA/WGCNA/results/WGCNA_classical_comparison_protected/WGCNA_module_colors_power8.rds (53 modules + grey).
#
# A. Module eigengenes (ME; moduleEigengenes) and variance explained by each ME (propVarExplained).
# B. Hub genes: module membership kME = cor(gene, ME) (signedKME) and intramodular connectivity kWithin (signed
#    adjacency, power 8, within module; intramodularConnectivity). Hub = kME >= 0.9 (Langfelder & Horvath tutorial
#    convention; reported with kWithin rank); top 20 per module listed.
# C. Module-trait association, two ways:
#    C1 standard WGCNA: Pearson cor(ME_protected, 0/1 traits) with corPvalueStudent; BH across modules x traits.
#       Optimistic: ComBat with the condition protected can inflate group differences (Nygaard et al. 2016) and the
#       36 samples are 12 plants sampled 3 times (not independent).
#    C2 primary: ME recomputed on the batch-UNcorrected rlog (data_files/Rlogs.csv) for the same module genes;
#       linear mixed model ME ~ genotype * time + batch + (1 | plant), plant = genotype:replicate (same plant at
#       0/6/24 hpi); lmerTest type-III ANOVA (Satterthwaite); BH across modules per term.
# D. Coordination of expression within modules (reviewer-facing question: are WGCNA modules coordinated, also
#    when genes are ranked by kME?). Per module and per kME-rank tier (top 10, 50, 100, 500, all):
#      mean pairwise Pearson r among genes (36 samples, protected matrix; tiers > 1000 genes: 1000 random genes),
#      median |r| of each gene's 12-condition mean profile with the ME condition profile;
#    null: 200 random gene sets of the same size from all 26,169 genes;
#    comparator: the manuscript's hub-anchored modules (partners with r >= 0.8077 to one of the 9,459 DE anchors,
#    searched among all 26,169 genes, >= 3 partners; module = partners). Caveat: hub-anchored partners are selected by r with the anchor, so their pairwise
#    coherence is partly by construction; WGCNA top-kME tiers are likewise selected by r with the ME.
# Outputs: 06_PCNWA/WGCNA/results/WGCNA_hubs_power8_protected/
# Run from plant_immunity_Vitis/:  Rscript 06_PCNWA/WGCNA/scripts/WGCNA_hubs_traits_coherence.R
###############################################################################
suppressPackageStartupMessages({ library(WGCNA); library(data.table); library(lme4); library(lmerTest) })
options(stringsAsFactors = FALSE); enableWGCNAThreads(6)
outd <- "06_PCNWA/WGCNA/results/WGCNA_hubs_power8_protected"; dir.create(outd, recursive = TRUE, showWarnings = FALSE)
power <- 8; set.seed(42)

rd_mat <- function(f) { d <- fread(f); m <- as.matrix(d[, -1]); rownames(m) <- d[[1]]; m }
Xp <- rd_mat("data_files/Rlogs_ComBat_protected.csv"); Xu <- rd_mat("data_files/Rlogs.csv")
stopifnot(identical(dim(Xp), c(26169L, 36L)), identical(rownames(Xp), rownames(Xu)), identical(colnames(Xp), colnames(Xu)))
meta <- fread("data_files/sample_metadata.csv")[match(colnames(Xp), sample_id)]
stopifnot(identical(meta$sample_id, colnames(Xp)))
meta[, `:=`(genotype = factor(genotype, c("Susceptible", "Rpv12", "Rpv12+1", "Rpv12+1+3")),
            time = factor(time, c(0, 6, 24)), batch = factor(batch), plant = factor(paste(genotype, replicate, sep = "_")))]
stopifnot(all(table(meta$plant) == 3L), nlevels(meta$plant) == 12L)
colors <- readRDS("06_PCNWA/WGCNA/results/WGCNA_classical_comparison_protected/WGCNA_module_colors_power8.rds")
stopifnot(identical(names(colors), rownames(Xp)))
mods <- setdiff(names(sort(table(colors), decreasing = TRUE)), "grey")
stopifnot(length(mods) == 53L, max(table(colors[colors != "grey"])) == 5499L)
ids <- fread("data_files/26169genes_with_AthalHomologs_allIDs_exprPatterns_TAIR10ids.csv")
athal <- setNames(ids$Athal.common.NAme, ids$PN40024_genotype_ENSMBL_ID)
de9459 <- fread("02_Normalization_and_DGEA/DESeq2_classic/results/DE_deseq2_NB_BE_model_9459genes.csv", header = FALSE)[[1]]

## ---- A/B. eigengenes, kME, kWithin ----------------------------------------------------
dP <- t(Xp); dU <- t(Xu)
meP <- moduleEigengenes(dP, colors, excludeGrey = TRUE)
MEp <- meP$eigengenes; names(MEp) <- sub("^ME", "", names(MEp)); MEp <- MEp[, mods]
pve <- setNames(as.numeric(meP$varExplained), sub("^ME", "", names(meP$eigengenes)))[mods]
kME <- as.matrix(signedKME(dP, MEp)); colnames(kME) <- mods
MEu <- moduleEigengenes(dU, colors, excludeGrey = TRUE)$eigengenes; names(MEu) <- sub("^ME", "", names(MEu)); MEu <- MEu[, mods]
kin <- rbindlist(lapply(mods, function(m) { g <- names(colors)[colors == m]
  A <- adjacency(dP[, g], power = power, type = "signed"); k <- rowSums(A) - 1
  data.table(gene = g, module = m, kWithin = k, kWithin_rank = rank(-k, ties.method = "min")) }))
mm <- kin[, .(gene, module, kWithin, kWithin_rank, kME = kME[cbind(gene, module)])]
mm[, `:=`(kME_rank = rank(-kME, ties.method = "min"), module_size = .N), by = module]
mm[, `:=`(hub_kME09 = kME >= 0.9, Athal = athal[gene], DE_9459 = gene %in% de9459)]
setorder(mm, module, kME_rank)
fwrite(mm, file.path(outd, "module_membership_kME_kWithin.csv"))
fwrite(as.data.table(kME, keep.rownames = "gene"), file.path(outd, "kME_all_genes_all_modules.csv.gz"))
hubs <- mm[hub_kME09 == TRUE]; fwrite(hubs, file.path(outd, "hub_genes_kME09.csv"))
fwrite(mm[kME_rank <= 20], file.path(outd, "top20_kME_per_module.csv"))

## ---- C. module-trait --------------------------------------------------------------------
tr <- data.table(resistant = as.integer(meta$genotype != "Susceptible"),
                 Rpv12 = as.integer(meta$genotype == "Rpv12"), Rpv12_1 = as.integer(meta$genotype == "Rpv12+1"),
                 Rpv12_1_3 = as.integer(meta$genotype == "Rpv12+1+3"), Susceptible = as.integer(meta$genotype == "Susceptible"),
                 hpi0 = as.integer(meta$time == "0"), hpi6 = as.integer(meta$time == "6"), hpi24 = as.integer(meta$time == "24"))
C <- cor(MEp, tr); P <- corPvalueStudent(C, nrow(tr))
c1 <- data.table(module = rep(mods, ncol(tr)), trait = rep(colnames(tr), each = length(mods)), r = as.vector(C), p = as.vector(P))
c1[, FDR := p.adjust(p, "BH")]
fwrite(c1, file.path(outd, "module_trait_WGCNA_cor_protected.csv"))
c2 <- rbindlist(lapply(mods, function(m) {
  d <- cbind(meta, ME = MEu[[m]])
  f <- suppressMessages(lmer(ME ~ genotype * time + batch + (1 | plant), data = d, REML = TRUE))
  a <- anova(f, type = 3)
  data.table(module = m, term = rownames(a), F = a$`F value`, df_den = a$DenDF, p = a$`Pr(>F)`, singular = isSingular(f),
             plant_var_share = { v <- as.data.frame(VarCorr(f))$vcov; v[1] / sum(v) }) }))
c2[, FDR := p.adjust(p, "BH"), by = term]
fwrite(c2, file.path(outd, "module_trait_LMM_uncorrected_ME.csv"))

## ---- D. coordination ----------------------------------------------------------------------
cond <- paste(meta$genotype, meta$time, sep = "_")
condmean <- function(X) t(apply(X, 1, function(v) tapply(v, cond, mean)))
CMp <- condmean(Xp)
mpr <- function(g) { if (length(g) > 1000) g <- sample(g, 1000); r <- cor(dP[, g]); mean(r[upper.tri(r)]) }
prof <- function(g, m) { me_c <- tapply(MEp[[m]], cond, mean); median(abs(cor(t(CMp[g, , drop = FALSE]), me_c))) }
tiers <- c(10, 50, 100, 500, Inf)
coh <- rbindlist(lapply(mods, function(m) { x <- mm[module == m]
  rbindlist(lapply(tiers, function(t) { g <- x[kME_rank <= t, gene]; if (is.finite(t) && length(g) < t) return(NULL)
    data.table(module = m, module_size = nrow(x), tier = if (is.finite(t)) paste0("top", t) else "all", n = length(g),
               mean_pairwise_r = mpr(g), median_abs_r_condprofile_vs_ME = prof(g, m), median_kME = median(x[kME_rank <= t, kME])) })) }))
coh <- merge(coh, data.table(module = mods, ME_var_explained = pve), by = "module")
sizes <- sort(unique(coh$n))
null <- rbindlist(lapply(sizes, function(n) data.table(n = n, rep = 1:200,
          r = replicate(200, mpr(sample(rownames(Xp), min(n, 1000)))))))
nullq <- null[, .(null_mean = mean(r), null_q95 = quantile(r, 0.95)), by = n]
coh <- merge(coh, nullq, by = "n"); setorder(coh, -module_size, n)
fwrite(coh, file.path(outd, "module_coordination_by_kME_tier.csv"))
# module-level kME profile
kprof <- mm[, .(module_size = .N, ME_var_explained = pve[module[1]], median_kME = median(kME), pct_kME_ge09 = round(100 * mean(kME >= 0.9), 1),
                pct_kME_ge08 = round(100 * mean(kME >= 0.8), 1), pct_kME_lt05 = round(100 * mean(kME < 0.5), 1), n_hubs_kME09 = sum(kME >= 0.9)), by = module]
fwrite(kprof[order(-module_size)], file.path(outd, "module_kME_profile.csv"))
# comparator: hub-anchored modules (manuscript rule, r >= 0.8077 among the 9,459 DE genes)
# same rule as network_robustness/gcna_module_builder.R: anchors = 9,459 DE genes, partners = any of the 26,169 genes with
# r >= r_cutoff (exact top-0.5% value from r_cutoff_derivation.csv), anchor itself excluded, >= 3 partners; module = partners
rcut <- fread("06_PCNWA/combat_protected/results/GCNA_rebuild_9459panel_FDR_datadriven_rcutoff/r_cutoff_derivation.csv")$r_cutoff_top0.5pct
Ra <- cor(dP[, de9459], dP)
part <- lapply(seq_along(de9459), function(i) setdiff(colnames(dP)[Ra[i, ] >= rcut], de9459[i]))
keep <- which(lengths(part) >= 3); cat("hub-anchored modules:", length(keep), "\n"); stopifnot(length(keep) == 7299L)
ha <- rbindlist(lapply(keep, function(i) { g <- part[[i]]; if (length(g) > 1000) g <- sample(g, 1000); r <- cor(dP[, g])
  data.table(anchor = de9459[i], n = length(part[[i]]), mean_pairwise_r = mean(r[upper.tri(r)])) }))
rm(Ra)
fwrite(ha, file.path(outd, "hub_anchored_modules_coordination.csv"))
cat("\nModule kME profile (largest 12):\n"); print(kprof[order(-module_size)][1:12])
cat("\nCoordination, largest 6 modules:\n"); print(coh[module %in% mods[1:6], .(module, tier, n, mean_pairwise_r = round(mean_pairwise_r, 3),
      null_q95 = round(null_q95, 3), condprof = round(median_abs_r_condprofile_vs_ME, 3), median_kME = round(median_kME, 3))])
cat("\nHub-anchored modules: mean pairwise r, quantiles:\n"); print(quantile(ha$mean_pairwise_r, c(0, .05, .25, .5, .75, .95, 1)))
cat("\nLMM (uncorrected ME), modules with FDR < 0.05 per term:\n"); print(c2[FDR < 0.05, .N, by = term])
cat("\nHubs (kME >= 0.9):", nrow(hubs), "genes in", uniqueN(hubs$module), "modules\n")
saveRDS(list(MEp = MEp, MEu = MEu, pve = pve, meta = meta), file.path(outd, "eigengenes.rds"))
writeLines(capture.output(sessionInfo()), file.path(outd, "sessionInfo.txt"))
