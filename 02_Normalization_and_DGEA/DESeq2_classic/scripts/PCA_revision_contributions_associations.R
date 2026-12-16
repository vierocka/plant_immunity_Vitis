## PCA revision checks (BMC R2.M3, "PCA over-interpreted"). 2026-12-08.
## 1) Summed contribution of the top-50 contributing genes per PC vs the rest; genes needed for 50/80% of each PC.
## 2) Variance in PC scores explained by genotype, time and batch (descriptive R^2), on the manuscript matrix
##    (protected-ComBat rlog, 26,169 genes, same prcomp call as PCA_protected_ComBat.R) and, as a check without ComBat,
##    on uncorrected rlog with batch in the model (lm, type-II F tests via car::Anova if available).
## Output: results/PCA_revision/{PC_top50_contribution.csv, PC_score_associations.csv}
suppressMessages(library(data.table))
od <- "02_Normalization_and_DGEA/DESeq2_classic/results/PCA_revision"
md <- fread("data_files/sample_metadata.csv")
load_mat <- function(f) { t <- fread(f); m <- as.matrix(t[, -1]); rownames(m) <- t[[1]]; m[, md$sample_id] }
run <- function(f, label) {
  m <- load_mat(f); p <- prcomp(t(m), center = TRUE, scale. = FALSE)
  v <- 100 * p$sdev^2 / sum(p$sdev^2)
  con <- rbindlist(lapply(1:6, function(i) { c2 <- sort(p$rotation[, i]^2, decreasing = TRUE) * 100
    data.table(matrix = label, PC = i, var_pct = v[i], top50_contribution_pct = sum(c2[1:50]),
               rest_contribution_pct = 100 - sum(c2[1:50]), expected_if_uniform_top50 = 100 * 50 / length(c2),
               genes_for_50pct = which(cumsum(c2) >= 50)[1], genes_for_80pct = which(cumsum(c2) >= 80)[1],
               n_genes = length(c2)) }))
  sc <- data.table(md, p$x[, 1:6]); sc[, `:=`(genotype = factor(genotype), time = factor(time), batch = factor(batch))]
  ass <- rbindlist(lapply(1:6, function(i) { y <- sc[[paste0("PC", i)]]
    r2 <- function(f) summary(lm(f, data = cbind(sc, y = y)))$r.squared
    fit <- lm(y ~ genotype * time + batch, data = cbind(sc, y = y)); a <- anova(fit)
    data.table(matrix = label, PC = i, R2_genotype = r2(y ~ genotype), R2_time = r2(y ~ time), R2_batch = r2(y ~ batch),
               R2_full = summary(fit)$r.squared,
               p_genotype = a["genotype", "Pr(>F)"], p_time = a["time", "Pr(>F)"],
               p_interaction = a["genotype:time", "Pr(>F)"], p_batch = a["batch", "Pr(>F)"]) }))
  list(con, ass, sc)
}
a <- run("data_files/Rlogs_ComBat_protected.csv", "protected_ComBat_rlog (manuscript)")
b <- run("data_files/Rlogs.csv", "uncorrected_rlog (batch in model)")
con <- rbind(a[[1]], b[[1]]); ass <- rbind(a[[2]], b[[2]])
ass[, `:=`(FDR_genotype = p.adjust(p_genotype, "BH"), FDR_time = p.adjust(p_time, "BH"),
           FDR_interaction = p.adjust(p_interaction, "BH"), FDR_batch = p.adjust(p_batch, "BH")), by = matrix]
fwrite(con, file.path(od, "PC_top50_contribution.csv")); fwrite(ass, file.path(od, "PC_score_associations.csv"))
fwrite(a[[3]], file.path(od, "PC_scores_protected_ComBat.csv"))
print(con, digits = 3); print(ass[, .(matrix, PC, R2_genotype, R2_time, R2_batch, FDR_genotype, FDR_time, FDR_interaction, FDR_batch)], digits = 2)
## per-genotype mean PC scores (manuscript matrix) to check the verbal claims
print(a[[3]][, lapply(.SD, function(x) round(mean(x), 1)), by = .(genotype, time), .SDcols = paste0("PC", 1:4)][order(genotype, time)])
