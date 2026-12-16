## DESeq2: 2023 read counts (featureCounts -p, reads) vs re-counted fragments (--countReadPairs). BMC revision 2026-12-08.
## Same model as 02_Normalization_and_DGEA/DESeq2_classic/scripts/DGEA_check_mod.R (canonical): rowSums >= 15,
## ~ batch + condition, Wald test per contrast (relevel to matching Susceptible time point), apeglm,
## DE = padj (zero null) < 0.05 & |apeglm log2FC| > 1. FSOS / threshold-test sensitivities not repeated.
## Step 1 reproduces the manuscript's 9,459 DE genes from RawCounts.csv (check); step 2 runs the pair counts.
## Run from plant_immunity_Vitis/.
suppressMessages({library(DESeq2); library(data.table); library(BiocParallel)})
register(MulticoreParam(8))
D <- "01_QC_and_Filtering/recount_read_pairs"
rc <- fread("data_files/RawCounts.csv"); reads <- as.matrix(rc[,-1]); rownames(reads) <- rc$geneID
## ---- pair counts: library ID (e.g. B24) -> sample name (replicate, genotype digit, time digit)
gmap <- c("1" = "Rpv12", "2" = "Rpv12.1", "3" = "Rpv12.1.3", "4" = "Susceptible"); tmap <- c("1" = "0", "2" = "6", "4" = "24")
fs <- list.files(file.path(D, "fC_pairs"), pattern = "\\.count$", full.names = TRUE); stopifnot(length(fs) == 36)
pc <- sapply(fs, function(f) { x <- fread(f, skip = 1); setNames(x[[7]], x$Geneid) })
ids <- sub("\\.count$", "", basename(fs))
colnames(pc) <- paste(gmap[substr(ids, 2, 2)], tmap[substr(ids, 3, 3)], substr(ids, 1, 1), sep = ".")
## Library names C11/C12 carry a historical typo (VK 2026-12-08): C11 = Rpv12 6 hpi C, C12 = Rpv12 0 hpi C, as in RawCounts.csv
## (identical counts) and confirmed by clock genes (LHY, PRR5, ELF4, LUX). Swap to match the analysis matrix.
sw <- match(c("C11", "C12"), ids); colnames(pc)[sw] <- c("Rpv12.6.C", "Rpv12.0.C")
pairs <- pc[rownames(reads), colnames(reads)]; storage.mode(pairs) <- "integer"
## check sample mapping: each pair-count column must correlate best with its own read-count column
cm <- cor(log1p(pairs), log1p(reads)); stopifnot(all(apply(cm, 1, which.max) == seq_len(36)))
ratio <- colSums(pairs) / colSums(reads); cat("pairs/reads per library:", round(range(ratio), 3), "\n")
## ---- design (batch list from DGEA_check_mod.R)
Batch1 <- c("Rpv12.0.A","Rpv12.0.B","Rpv12.0.C","Rpv12.1.0.A","Rpv12.1.0.B","Rpv12.1.0.C","Rpv12.1.3.0.A","Rpv12.1.3.0.B",
  "Rpv12.1.3.0.C","Susceptible.0.B","Rpv12.6.C","Rpv12.1.6.B","Rpv12.1.6.C","Rpv12.1.3.6.A","Rpv12.1.3.6.B","Rpv12.1.24.B",
  "Rpv12.1.24.C","Rpv12.1.3.24.C","Susceptible.24.C")
lev <- c("Rpv12.0","Rpv12.6","Rpv12.24","Rpv12.1.0","Rpv12.1.6","Rpv12.1.24","Rpv12.1.3.0","Rpv12.1.3.6","Rpv12.1.3.24",
  "Susceptible.0","Susceptible.6","Susceptible.24")
cd <- data.frame(condition = factor(sub("\\.[ABC]$", "", colnames(reads)), levels = lev),
                 batch = factor(ifelse(colnames(reads) %in% Batch1, "B1", "B2")), row.names = colnames(reads))
cmps <- expand.grid(g = c("Rpv12", "Rpv12.1", "Rpv12.1.3"), t = c("0", "6", "24"), stringsAsFactors = FALSE)
run <- function(m, label) {
  m <- m[rowSums(m) >= 15, ]
  dds <- DESeqDataSetFromMatrix(m, cd, ~ batch + condition); dds$condition <- relevel(dds$condition, "Susceptible.0")
  dds <- DESeq(dds, parallel = TRUE, quiet = TRUE)
  rbindlist(lapply(seq_len(nrow(cmps)), function(i) {
    lv <- paste(cmps$g[i], cmps$t[i], sep = "."); rf <- paste0("Susceptible.", cmps$t[i])
    d2 <- dds; d2$condition <- relevel(d2$condition, rf); d2 <- nbinomWaldTest(d2, quiet = TRUE)
    cn <- paste0("condition_", lv, "_vs_", rf)
    r0 <- results(d2, name = cn, alpha = 0.05); rs <- lfcShrink(d2, coef = cn, res = r0, type = "apeglm", quiet = TRUE)
    data.table(counts = label, contrast = lv, gene = rownames(r0), baseMean = r0$baseMean, stat = r0$stat,
               padj = r0$padj, lfc_apeglm = rs$log2FoldChange,
               DE = !is.na(r0$padj) & r0$padj < 0.05 & abs(rs$log2FoldChange) > 1)
  }))
}
res <- rbind(run(reads, "reads_2023"), run(pairs, "read_pairs"))
fwrite(res, file.path(D, "DESeq2_reads_vs_pairs_all.tsv.gz"), sep = "\t")
w <- dcast(res, contrast + gene ~ counts, value.var = c("DE", "lfc_apeglm", "stat", "padj"))
ndeg_reads <- uniqueN(res[counts == "reads_2023" & DE == TRUE, gene]); ndeg_pairs <- uniqueN(res[counts == "read_pairs" & DE == TRUE, gene])
canon <- fread("02_Normalization_and_DGEA/DESeq2_classic/results/DE_deseq2_NB_BE_model_9459genes.csv", header = FALSE)[[1]]
cat("union DE genes: reads", ndeg_reads, "(manuscript 9,459; identical set:", setequal(unique(res[counts=="reads_2023" & DE==TRUE, gene]), canon), ")",
    " pairs", ndeg_pairs, "\n")
summ <- w[!is.na(DE_reads_2023) | !is.na(DE_read_pairs), .(
  genes_tested_both = sum(!is.na(stat_reads_2023) & !is.na(stat_read_pairs)),
  DE_reads = sum(DE_reads_2023 %in% TRUE), DE_pairs = sum(DE_read_pairs %in% TRUE),
  DE_both = sum(DE_reads_2023 %in% TRUE & DE_read_pairs %in% TRUE),
  only_reads = sum(DE_reads_2023 %in% TRUE & !(DE_read_pairs %in% TRUE)),
  only_pairs = sum(DE_read_pairs %in% TRUE & !(DE_reads_2023 %in% TRUE)),
  r_lfc = cor(lfc_apeglm_reads_2023, lfc_apeglm_read_pairs, use = "complete.obs"),
  r_wald = cor(stat_reads_2023, stat_read_pairs, use = "complete.obs"),
  median_wald_ratio = median(abs(stat_read_pairs / stat_reads_2023), na.rm = TRUE)), by = contrast]
summ[, jaccard := DE_both / (DE_reads + DE_pairs - DE_both)]
print(summ, digits = 3); fwrite(summ, file.path(D, "DESeq2_reads_vs_pairs_summary.csv"))
## where do the discordant calls sit? baseMean of genes lost with pairs
lost <- w[DE_reads_2023 %in% TRUE & !(DE_read_pairs %in% TRUE)]
cat("discordant (DE only with reads): n =", nrow(lost), "; median baseMean (pairs model) =",
    round(median(res[counts == "read_pairs"][lost, on = .(contrast, gene)]$baseMean, na.rm = TRUE), 1), "\n")
cat("median |apeglm LFC| of these (reads):", round(median(abs(lost$lfc_apeglm_reads_2023)), 2),
    "; median padj with pairs:", signif(median(lost$padj_read_pairs, na.rm = TRUE), 2), "\n")
writeLines(capture.output(sessionInfo()), file.path(D, "DESeq2_reads_vs_pairs_sessionInfo.txt"))
