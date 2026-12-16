## VK 2026-12-11: is the DEG set "genotype 0 hpi vs susceptible 0 hpi" the same as "genotype 0 hpi vs susceptible 6 hpi" and
## "genotype 0 hpi vs susceptible 24 hpi"? The genotype side is fixed; only the susceptible time point changes.
## Susceptible 6 vs 0 hpi differ by 2 DEGs, so retention against the 6 hpi reference = baseline (replicate noise, threshold).
## If the susceptible control acquired at 24 hpi part of the genotype's 0 hpi state, genes up (down) in the genotype vs the
## susceptible 0 hpi reference should be lost more often against the 24 hpi reference than against the 6 hpi reference.
## Model and DE rule = manuscript (fit_contrast() of DGEA_check_mod.R; DESeq2 ~ batch + condition, apeglm, FDR < 0.05 & |log2FC| > 1).
## Paired test per genotype x direction: McNemar (genes of the 0 hpi-reference set; retained vs lost at 6 and at 24 hpi).
## Run from plant_immunity_Vitis/: Rscript 02_Normalization_and_DGEA/DESeq2_classic/scripts/reference_time_retention.R
suppressPackageStartupMessages({ library(DESeq2); library(apeglm) })
alpha <- 0.05; lfc_threshold <- 1; fsos_threshold <- 0.01
base <- "02_Normalization_and_DGEA"; out <- file.path(base, "DESeq2_classic/results/DGEA_reanalysis")
src_lines <- readLines(file.path(base, "DESeq2_classic/scripts/DGEA_check_mod.R"))
a <- grep("^fit_contrast <- function", src_lines); b <- a + which(src_lines[(a + 1):length(src_lines)] == "}")[1]
eval(parse(text = src_lines[a:b]))
source(file.path(base, "DESeq2_classic/scripts/dgea_stat_helpers.R"))
cnt <- read.delim("data_files/RawCounts.csv", header = TRUE, check.names = FALSE)
m <- as.matrix(cnt[, -1]); storage.mode(m) <- "integer"; rownames(m) <- as.character(cnt[[1]])
m <- m[rowSums(m) >= 15, , drop = FALSE]
lev <- c("Rpv12.0", "Rpv12.6", "Rpv12.24", "Rpv12.1.0", "Rpv12.1.6", "Rpv12.1.24",
         "Rpv12.1.3.0", "Rpv12.1.3.6", "Rpv12.1.3.24", "Susceptible.0", "Susceptible.6", "Susceptible.24")
Batch1 <- c("Rpv12.0.A", "Rpv12.0.B", "Rpv12.0.C", "Rpv12.1.0.A", "Rpv12.1.0.B", "Rpv12.1.0.C",
            "Rpv12.1.3.0.A", "Rpv12.1.3.0.B", "Rpv12.1.3.0.C", "Susceptible.0.B", "Rpv12.6.C",
            "Rpv12.1.6.B", "Rpv12.1.6.C", "Rpv12.1.3.6.A", "Rpv12.1.3.6.B", "Rpv12.1.24.B", "Rpv12.1.24.C",
            "Rpv12.1.3.24.C", "Susceptible.24.C")
cd <- data.frame(condition = factor(sub("\\.[ABC]$", "", colnames(m)), levels = lev),
                 batch = factor(ifelse(colnames(m) %in% Batch1, "B1", "B2"), levels = c("B1", "B2")), row.names = colnames(m))
stopifnot(nrow(m) == 26169, !anyNA(cd$condition))
dds <- DESeqDataSetFromMatrix(m, cd, design = ~ batch + condition)
dds$condition <- relevel(dds$condition, ref = "Susceptible.0"); dds <- DESeq(dds, quiet = TRUE)

G0 <- c(Rpv12 = "Rpv12.0", `Rpv12+1` = "Rpv12.1.0", `Rpv12+1+3` = "Rpv12.1.3.0")
call <- function(r) setNames(ifelse(!is.na(r$padj_zero_null) & r$DE_primary, sign(r$log2FC_apeglm), 0), r$gene)
long <- list(); summ <- list()
for (g in names(G0)) {
  C <- lapply(c(`0` = 0, `6` = 6, `24` = 24), function(t) fit_contrast(dds, G0[[g]], paste0("Susceptible.", t), alpha, lfc_threshold, fsos_threshold))
  for (t in names(C)) long[[paste(g, t)]] <- data.frame(genotype_0hpi = g, susceptible_hpi = as.integer(t), C[[t]][, c("gene", "log2FC_apeglm", "padj_zero_null", "DE_primary")])
  d <- lapply(C, call); genes <- Reduce(intersect, lapply(d, names)); d <- lapply(d, `[`, genes)
  for (dir in c(1, -1)) {
    s0 <- d[["0"]] == dir; r6 <- d[["6"]][s0] == dir; r24 <- d[["24"]][s0] == dir
    tab <- table(factor(r6, c(TRUE, FALSE)), factor(r24, c(TRUE, FALSE)))
    jac <- function(x, y) sum(x & y) / sum(x | y)
    summ[[length(summ) + 1]] <- data.frame(genotype_0hpi = g, direction = ifelse(dir > 0, "higher in genotype", "lower in genotype"),
      n_vs_susc_0 = sum(s0), n_vs_susc_6 = sum(d[["6"]] == dir), n_vs_susc_24 = sum(d[["24"]] == dir),
      retained_at_6 = round(mean(r6), 3), retained_at_24 = round(mean(r24), 3),
      lost_at_24_only = tab["TRUE", "FALSE"], lost_at_6_only = tab["FALSE", "TRUE"],
      p_mcnemar = mcnemar.test(tab)$p.value,
      jaccard_0_6 = round(jac(s0, d[["6"]] == dir), 3), jaccard_0_24 = round(jac(s0, d[["24"]] == dir), 3),
      new_at_24_not_at_0 = sum(d[["24"]] == dir & !s0))
  }
}
summ <- do.call(rbind, summ); summ$fdr_bh <- p.adjust(summ$p_mcnemar, "BH")
write.csv(summ, file.path(out, "reference_time_retention_summary.csv"), row.names = FALSE)
write.csv(do.call(rbind, long), gzfile(file.path(out, "reference_time_retention_gene_level.csv.gz")), row.names = FALSE)
options(width = 250); print(summ, row.names = FALSE)
