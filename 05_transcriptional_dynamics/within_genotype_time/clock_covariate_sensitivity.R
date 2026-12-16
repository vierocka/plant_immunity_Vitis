## Sensitivity: canonical DESeq2 contrasts (each resistant genotype vs Susceptible, same time point) with and without the
## per-sample clock "evening score" (z(PRR5, ELF4, LUX) mean - z(LHY), protected-ComBat rlog; validated by 20 independent
## clock genes, clock_panel_validation.csv) as a covariate. Also within-genotype time contrasts. BMC revision 2026-12-09.
## Caveat: the score is derived from the data and may absorb genotype-linked clock differences, not only sampling time.
suppressMessages({library(DESeq2); library(data.table); library(BiocParallel)}); register(MulticoreParam(10))
od <- "05_transcriptional_dynamics/within_genotype_time"
rc <- fread("data_files/RawCounts.csv"); m <- as.matrix(rc[, -1]); rownames(m) <- rc$geneID; m <- m[rowSums(m) >= 15, ]
md <- fread("data_files/sample_metadata.csv"); stopifnot(identical(md$sample_id, colnames(m)))
cs <- fread(file.path(od, "clock_evening_score_per_sample.csv")); md$clock <- cs$evening_score[match(md$sample_id, cs$sample_id)]
gk <- c(Rpv12 = "Rpv12", `Rpv12+1` = "Rpv12.1", `Rpv12+1+3` = "Rpv12.1.3", Susceptible = "Susceptible")
cd <- data.frame(row.names = md$sample_id, batch = factor(md$batch), clock = as.numeric(scale(md$clock)),
                 condition = factor(paste(gk[md$genotype], md$time, sep = ".")))
run <- function(design, tag) {
  dds <- DESeqDataSetFromMatrix(m, cd, design); dds <- DESeq(dds, parallel = TRUE, quiet = TRUE)
  ctr <- c(lapply(gk[1:3], function(g) lapply(c(0, 6, 24), function(t) c(paste(g, t, sep = "."), paste("Susceptible", t, sep = ".")))),
           lapply(gk, function(g) list(c(paste(g, 6, sep = "."), paste(g, 0, sep = ".")), c(paste(g, 24, sep = "."), paste(g, 0, sep = ".")))))
  ctr <- unlist(ctr, recursive = FALSE)
  rbindlist(lapply(ctr, function(cc) {
    d2 <- dds; d2$condition <- relevel(d2$condition, cc[2]); d2 <- nbinomWaldTest(d2, quiet = TRUE)
    cn <- paste0("condition_", cc[1], "_vs_", cc[2]); r0 <- results(d2, name = cn, alpha = 0.05)
    rs <- lfcShrink(d2, coef = cn, res = r0, type = "apeglm", quiet = TRUE)
    data.table(model = tag, contrast = paste(cc, collapse = "_vs_"), gene = rownames(r0), log2FC_apeglm = rs$log2FoldChange,
               stat = r0$stat, padj = r0$padj, DE = !is.na(r0$padj) & r0$padj < 0.05 & abs(rs$log2FoldChange) > 1) })) }
res <- rbind(run(~ batch + condition, "batch_condition"), run(~ batch + clock + condition, "batch_clock_condition"))
fwrite(res, file.path(od, "clock_covariate_all_genes.tsv.gz"), sep = "\t")
w <- dcast(res, contrast + gene ~ model, value.var = c("DE", "stat", "log2FC_apeglm"))
s <- w[, .(DE_without_clock = sum(DE_batch_condition), DE_with_clock = sum(DE_batch_clock_condition),
           shared = sum(DE_batch_condition & DE_batch_clock_condition),
           r_wald = round(cor(stat_batch_condition, stat_batch_clock_condition, use = "complete.obs"), 3)), by = contrast]
fwrite(s, file.path(od, "clock_covariate_DE_counts.csv")); options(width = 200); print(s)
writeLines(capture.output(sessionInfo()), file.path(od, "sessionInfo_clock.txt"))
