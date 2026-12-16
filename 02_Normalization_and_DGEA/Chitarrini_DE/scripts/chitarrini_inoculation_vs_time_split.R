## Split Chitarrini et al. 2020 (single Rpv12 genotype; mock and inoculated at 0/12/24... h) temporal change into
##   (a) inoculation part:   inoculated X h vs mock X h  (time-matched)
##   (b) time/handling part: mock X h vs mock 0 h
##   (c) total (as in the manuscript): inoculated X h vs mock 0 h
## and test which part our Rpv12 temporal changes (6 vs 0 hpi, 24 vs 0 hpi; DESeq2 ~batch + condition, all 36
## libraries = model "A_batch_condition" of DGEA_check_within_genotype_temporal.R) overlap. BMC revision, 2026-12-08.
## Chitarrini contrasts: same fit as DGEA_check_within_genotype_temporal.R (subset of the two groups, ~condition, Wald,
## apeglm; DE = padj < 0.05 & |apeglm log2FC| > 1; rowSums >= 15 on the full Chitarrini matrix).
## Our 6 hpi is compared with their 12 h (nearest available, as in the manuscript).
## Run from 02_Normalization_and_DGEA/Chitarrini_DE/. Output: results/inoculation_vs_time_split/
suppressMessages({library(DESeq2); library(apeglm); library(data.table)})
od <- "results/inoculation_vs_time_split"; dir.create(od, showWarnings = FALSE, recursive = TRUE)
fit_contrast <- function(counts, level_cols, ref_cols, level_name, ref_name) {
  keep <- c(level_cols, ref_cols)
  cond <- factor(ifelse(keep %in% level_cols, level_name, ref_name), levels = c(ref_name, level_name))
  dds <- DESeqDataSetFromMatrix(counts[, keep], data.frame(condition = cond, row.names = keep), ~condition)
  dds <- DESeq(dds, quiet = TRUE); cn <- paste0("condition_", level_name, "_vs_", ref_name)
  r0 <- results(dds, name = cn, alpha = 0.05); rs <- lfcShrink(dds, coef = cn, res = r0, type = "apeglm", quiet = TRUE)
  data.table(gene = rownames(dds), lfc = rs$log2FoldChange, stat = r0$stat, padj = r0$padj,
             DE = !is.na(r0$padj) & r0$padj < 0.05 & abs(rs$log2FoldChange) > 1)
}
## ---- Chitarrini metadata (copied from DGEA_check_within_genotype_temporal.R)
meta <- data.table(run = c("ERR2987432","ERR2987443","ERR2987454","ERR2987435","ERR2987446","ERR2987457",
  "ERR2987436","ERR2987447","ERR2987458","ERR2987437","ERR2987448","ERR2987459","ERR2987438","ERR2987449","ERR2987460",
  "ERR2987439","ERR2987450","ERR2987461","ERR2987440","ERR2987451","ERR2987462","ERR2987441","ERR2987452","ERR2987463",
  "ERR2987442","ERR2987453","ERR2987464","ERR2987433","ERR2987444","ERR2987455","ERR2987434","ERR2987445","ERR2987456"),
  hpi = c(rep(0,3), rep(12,6), rep(24,6), rep(48,6), rep(96,6), rep(120,6)),
  treatment = c(rep("mock",3), rep(c(rep("mock",3), rep("inoculated",3)), 5)))
raw <- fread("data/chitarrini2020_all_samples.counts.tsv", skip = "Geneid")
cm <- as.matrix(raw[, -(1:6)]); rownames(cm) <- raw$Geneid
colnames(cm) <- sub("_Aligned\\.sortedByCoord\\.out\\.bam$", "", basename(colnames(cm)))
cm <- cm[grepl("^Vitvi", rownames(cm)), ]; cm <- cm[rowSums(cm) >= 15, ]
meta <- meta[run %in% colnames(cm)]
cols <- function(tr, h) meta[treatment == tr & hpi == h, run]
for (h in c(12, 24)) stopifnot(length(cols("mock", h)) == 3, length(cols("inoculated", h)) == 3)
stopifnot(length(cols("mock", 0)) == 3)
chit <- list(
  inoc12_v_mock12 = fit_contrast(cm, cols("inoculated", 12), cols("mock", 12), "inoc12", "mock12"),
  mock12_v_mock0  = fit_contrast(cm, cols("mock", 12), cols("mock", 0), "mock12", "mock0"),
  inoc12_v_mock0  = fit_contrast(cm, cols("inoculated", 12), cols("mock", 0), "inoc12", "mock0"),
  inoc24_v_mock24 = fit_contrast(cm, cols("inoculated", 24), cols("mock", 24), "inoc24", "mock24"),
  mock24_v_mock0  = fit_contrast(cm, cols("mock", 24), cols("mock", 0), "mock24", "mock0"),
  inoc24_v_mock0  = fit_contrast(cm, cols("inoculated", 24), cols("mock", 0), "inoc24", "mock0"))
for (n in names(chit)) fwrite(chit[[n]], file.path(od, paste0("chit_", n, ".csv")))
## ---- our Rpv12 temporal contrasts (batch model A)
own <- fread("results/DGEA_check_results/own_Rpv12_temporal_contrasts_batch_models.csv")
own <- list(`6v0` = own[model_contrast == "condition_Rpv12.6_vs_Rpv12.0"],
            `24v0` = own[model_contrast == "condition_Rpv12.24_vs_Rpv12.0"])
pairs <- list(c("6v0", "inoc12_v_mock12"), c("6v0", "mock12_v_mock0"), c("6v0", "inoc12_v_mock0"),
              c("24v0", "inoc24_v_mock24"), c("24v0", "mock24_v_mock0"), c("24v0", "inoc24_v_mock0"))
res <- rbindlist(lapply(pairs, function(p) {
  o <- own[[p[1]]]; c <- chit[[p[2]]]; u <- intersect(o$gene, c$gene)
  o <- o[match(u, gene)]; c <- c[match(u, gene)]
  N <- length(u); a <- o$DE %in% TRUE; b <- c$DE %in% TRUE; k <- sum(a & b)
  sh <- which(a & b); same <- sum(sign(o$log2FC_apeglm[sh]) == sign(c$lfc[sh]))
  pu_o <- mean(o$log2FC_apeglm[a] > 0); pu_c <- mean(c$lfc[b] > 0)
  exp_same <- pu_o * pu_c + (1 - pu_o) * (1 - pu_c)
  ft <- if (k > 0) fisher.test(table(factor(sign(o$log2FC_apeglm[sh]), c(-1, 1)), factor(sign(c$lfc[sh]), c(-1, 1))),
                               alternative = "greater") else list(p.value = NA, estimate = NA)
  data.table(own = p[1], chitarrini = p[2], genes_tested_both = N, own_DE = sum(a), chit_DE = sum(b), shared = k,
    fold_enrichment = k / (sum(a) * sum(b) / N),
    p_overlap_hyper = phyper(k - 1, sum(b), N - sum(b), sum(a), lower.tail = FALSE),
    same_direction = same, direction_pct = 100 * same / max(k, 1), expected_pct = 100 * exp_same,
    fisher_p_direction = ft$p.value,
    spearman_lfc_all_genes = cor(o$log2FC_apeglm, c$lfc, method = "spearman", use = "complete.obs"))
}))
## threshold-free: our LFC regressed on both Chitarrini parts jointly (all genes tested in both)
joint <- rbindlist(lapply(list(c("6v0", "12"), c("24v0", "24")), function(p) {
  o <- own[[p[1]]]; i <- chit[[paste0("inoc", p[2], "_v_mock", p[2])]]; t <- chit[[paste0("mock", p[2], "_v_mock0")]]
  u <- Reduce(intersect, list(o$gene, i$gene, t$gene))
  d <- na.omit(data.table(own = o$log2FC_apeglm[match(u, o$gene)], inoc = i$lfc[match(u, i$gene)], time = t$lfc[match(u, t$gene)]))
  f <- summary(lm(own ~ inoc + time, data = d))
  data.table(own = p[1], chit_time = p[2], n = nrow(d), coef_inoculation = f$coefficients["inoc", 1],
             t_inoculation = f$coefficients["inoc", 3], coef_time_handling = f$coefficients["time", 1],
             t_time_handling = f$coefficients["time", 3], R2 = f$r.squared,
             partial_R2_inoc = summary(lm(resid(lm(own ~ time, d)) ~ resid(lm(inoc ~ time, d))))$r.squared,
             partial_R2_time = summary(lm(resid(lm(own ~ inoc, d)) ~ resid(lm(time ~ inoc, d))))$r.squared)
}))
fwrite(res, file.path(od, "overlap_own_Rpv12_vs_chitarrini_parts.csv")); fwrite(joint, file.path(od, "joint_regression_lfc.csv"))
options(width = 220); print(res, digits = 3); print(joint, digits = 3)
writeLines(capture.output(sessionInfo()), file.path(od, "sessionInfo.txt"))
