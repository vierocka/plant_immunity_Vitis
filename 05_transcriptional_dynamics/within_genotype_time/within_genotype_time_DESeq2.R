## Within-genotype temporal contrasts (6 vs 0, 24 vs 0, 24 vs 6 hpi) for all four genotypes. BMC revision 2026-12-09.
## Answers: R1 (more statistics; replace descriptive AED for "how much each genotype changed"), R2.M3.
## Model 1 (canonical): RawCounts.csv, rowSums >= 15, ~ batch + condition (as DGEA_check_mod.R); Wald; apeglm via
##   contrast-specific releveling; DE = padj < 0.05 & |apeglm log2FC| > 1.
## Model 2 (plant-aware sensitivity, DESeq2 vignette "individuals nested within groups"): ~ batch + genotype +
##   genotype:plant_n + genotype:time, plant_n = A/B/C within genotype; contrasts as genotype-specific time coefficients
##   (Wald on MLE; DE = padj < 0.05 & |MLE log2FC| > 1 -- apeglm not used here because contrasts combine coefficients).
## Note: 6 hpi samples were collected in the afternoon (0 and 24 hpi in the morning): 6-vs-0 includes diurnal change.
suppressMessages({library(DESeq2); library(data.table); library(BiocParallel)}); register(MulticoreParam(10))
od <- "05_transcriptional_dynamics/within_genotype_time"
rc <- fread("data_files/RawCounts.csv"); m <- as.matrix(rc[, -1]); rownames(m) <- rc$geneID; m <- m[rowSums(m) >= 15, ]
md <- fread("data_files/sample_metadata.csv"); stopifnot(identical(md$sample_id, colnames(m)))
Batch1 <- c("Rpv12.0.A","Rpv12.0.B","Rpv12.0.C","Rpv12.1.0.A","Rpv12.1.0.B","Rpv12.1.0.C","Rpv12.1.3.0.A","Rpv12.1.3.0.B",
  "Rpv12.1.3.0.C","Susceptible.0.B","Rpv12.6.C","Rpv12.1.6.B","Rpv12.1.6.C","Rpv12.1.3.6.A","Rpv12.1.3.6.B","Rpv12.1.24.B",
  "Rpv12.1.24.C","Rpv12.1.3.24.C","Susceptible.24.C")
stopifnot(all((md$batch == "B1") == (md$sample_id %in% Batch1)))
gk <- c(Rpv12 = "Rpv12", `Rpv12+1` = "Rpv12.1", `Rpv12+1+3` = "Rpv12.1.3", Susceptible = "Susceptible")
cd <- data.frame(row.names = md$sample_id, batch = factor(md$batch),
  genotype = factor(gk[md$genotype], levels = gk), time = factor(paste0("t", md$time), levels = c("t0", "t6", "t24")),
  plant_n = factor(md$replicate))
cd$condition <- factor(paste(cd$genotype, sub("t", "", cd$time), sep = "."))
pairs <- list(c("6", "0"), c("24", "0"), c("24", "6"))
## ---- Model 1
dds <- DESeqDataSetFromMatrix(m, cd, ~ batch + condition); dds <- DESeq(dds, parallel = TRUE, quiet = TRUE)
r1 <- rbindlist(lapply(gk, function(g) rbindlist(lapply(pairs, function(pp) {
  lv <- paste(g, pp[1], sep = "."); rf <- paste(g, pp[2], sep = ".")
  d2 <- dds; d2$condition <- relevel(d2$condition, rf); d2 <- nbinomWaldTest(d2, quiet = TRUE)
  cn <- paste0("condition_", lv, "_vs_", rf); r0 <- results(d2, name = cn, alpha = 0.05)
  rs <- lfcShrink(d2, coef = cn, res = r0, type = "apeglm", quiet = TRUE)
  data.table(model = "batch_condition", genotype = names(gk)[gk == g], contrast = paste0(pp[1], "v", pp[2]), gene = rownames(r0),
             baseMean = r0$baseMean, log2FC_MLE = r0$log2FoldChange, log2FC_apeglm = rs$log2FoldChange, stat = r0$stat,
             padj = r0$padj, DE = !is.na(r0$padj) & r0$padj < 0.05 & abs(rs$log2FoldChange) > 1) }))))
## ---- Model 2 (plant nested)
dds2 <- DESeqDataSetFromMatrix(m, cd, ~ batch + genotype + genotype:plant_n + genotype:time)
mm <- model.matrix(~ batch + genotype + genotype:plant_n + genotype:time, cd)
mm <- mm[, colSums(mm != 0) > 0]; stopifnot(qr(mm)$rank == ncol(mm))
dds2 <- DESeq(dds2, full = mm, parallel = TRUE, quiet = TRUE)
rn <- resultsNames(dds2)
r2 <- rbindlist(lapply(gk, function(g) rbindlist(lapply(pairs, function(pp) {
  coefn <- function(t) grep(paste0("^genotype", g, "\\.time", t, "$"), rn, value = TRUE)
  cv <- setNames(numeric(length(rn)), rn)
  if (pp[2] == "0") cv[coefn(paste0("t", pp[1]))] <- 1 else { cv[coefn("t24")] <- 1; cv[coefn("t6")] <- -1 }
  stopifnot(sum(abs(cv)) == ifelse(pp[2] == "0", 1, 2))
  r0 <- results(dds2, contrast = cv, alpha = 0.05)
  data.table(model = "batch_plant_nested", genotype = names(gk)[gk == g], contrast = paste0(pp[1], "v", pp[2]), gene = rownames(r0),
             baseMean = r0$baseMean, log2FC_MLE = r0$log2FoldChange, log2FC_apeglm = NA_real_, stat = r0$stat,
             padj = r0$padj, DE = !is.na(r0$padj) & r0$padj < 0.05 & abs(r0$log2FoldChange) > 1) }))))
res <- rbind(r1, r2); fwrite(res, file.path(od, "within_genotype_time_all_genes.tsv.gz"), sep = "\t")
summ <- res[, .(DE = sum(DE), up = sum(DE & log2FC_MLE > 0), down = sum(DE & log2FC_MLE < 0)), by = .(model, genotype, contrast)]
w <- dcast(res, genotype + contrast + gene ~ model, value.var = c("DE", "log2FC_MLE"))
agree <- w[, .(DE_both = sum(DE_batch_condition & DE_batch_plant_nested),
               jaccard = sum(DE_batch_condition & DE_batch_plant_nested) / sum(DE_batch_condition | DE_batch_plant_nested),
               r_lfc = cor(log2FC_MLE_batch_condition, log2FC_MLE_batch_plant_nested, use = "complete.obs")), by = .(genotype, contrast)]
summ <- merge(summ, agree, by = c("genotype", "contrast"), all.x = TRUE)
fwrite(summ, file.path(od, "within_genotype_time_DE_counts.csv"))
## union per genotype (any of the three time contrasts), model 1
un <- res[model == "batch_condition", .(genes_changing_any_time = uniqueN(gene[DE])), by = genotype]
fwrite(un, file.path(od, "within_genotype_time_union_counts.csv"))
options(width = 200); print(summ[order(model, genotype, contrast)], digits = 3); print(un)
writeLines(capture.output(sessionInfo()), file.path(od, "sessionInfo.txt"))
