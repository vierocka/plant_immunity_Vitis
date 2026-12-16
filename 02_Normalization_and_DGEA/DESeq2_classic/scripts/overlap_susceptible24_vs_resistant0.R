## Does the susceptible control's change from 0 to 24 hpi resemble the difference between Rpv12 and the control at 0 hpi?
## (VK 2026-12-11, from Figure 5A: susceptible 24 hpi looks like Rpv12 0 hpi for several of the 18 genes.)
## The 18 genes of Figure 5 were selected for differing between Rpv12 and the control at 0 hpi, so the test is genome-wide.
## Model and DE rule = manuscript: DESeq2 ~ batch + condition on raw counts (26,169 genes, row sum >= 15), Wald test,
## apeglm log2FC, DE = BH FDR < 0.05 & |log2FC| > 1 (fit_contrast() of DGEA_check_mod.R, reused verbatim).
## Overlap of direction-specific DEG sets: Jaccard index, odds ratio and one-sided Fisher exact test (enrichment), universe =
## genes tested in both contrasts. BH over all overlap tests of this script.
## Controls: (1) the same overlap for Rpv12+1 and Rpv12+1+3 at 0 hpi (they share the susceptible 0 hpi reference, so a
## shared-reference artefact affects them equally); (2) susceptible 6 vs 0 hpi; (3) opposite-direction overlaps;
## (4) reference-free: number of DEGs between each resistant genotype at 0 hpi and the susceptible control at 0, 6 and 24 hpi;
## (5) reference composition: refit with the susceptible 0 hpi reference restricted to replicates A and C, and to B alone.
## Run from plant_immunity_Vitis/: Rscript 02_Normalization_and_DGEA/DESeq2_classic/scripts/overlap_susceptible24_vs_resistant0.R
suppressPackageStartupMessages({ library(DESeq2); library(apeglm) })
alpha <- 0.05; lfc_threshold <- 1; fsos_threshold <- 0.01
base <- "02_Normalization_and_DGEA"
src_lines <- readLines(file.path(base, "DESeq2_classic/scripts/DGEA_check_mod.R"))
a <- grep("^fit_contrast <- function", src_lines); b <- a + which(src_lines[(a + 1):length(src_lines)] == "}")[1]
eval(parse(text = src_lines[a:b]))
source(file.path(base, "DESeq2_classic/scripts/dgea_stat_helpers.R"))
out <- file.path(base, "DESeq2_classic/results/DGEA_reanalysis")

## data block copied from DGEA_resistant_pairwise.R (checked there against the canonical run)
cnt <- read.delim("data_files/RawCounts.csv", header = TRUE, check.names = FALSE)
m <- as.matrix(cnt[, -1]); storage.mode(m) <- "integer"; rownames(m) <- as.character(cnt[[1]])
m <- m[rowSums(m) >= 15, , drop = FALSE]
lev <- c("Rpv12.0", "Rpv12.6", "Rpv12.24", "Rpv12.1.0", "Rpv12.1.6", "Rpv12.1.24",
         "Rpv12.1.3.0", "Rpv12.1.3.6", "Rpv12.1.3.24", "Susceptible.0", "Susceptible.6", "Susceptible.24")
Batch1 <- c("Rpv12.0.A", "Rpv12.0.B", "Rpv12.0.C", "Rpv12.1.0.A", "Rpv12.1.0.B", "Rpv12.1.0.C",
            "Rpv12.1.3.0.A", "Rpv12.1.3.0.B", "Rpv12.1.3.0.C", "Susceptible.0.B", "Rpv12.6.C",
            "Rpv12.1.6.B", "Rpv12.1.6.C", "Rpv12.1.3.6.A", "Rpv12.1.3.6.B", "Rpv12.1.24.B", "Rpv12.1.24.C",
            "Rpv12.1.3.24.C", "Susceptible.24.C")
mk_dds <- function(cond) {
  cd <- data.frame(condition = cond, batch = factor(ifelse(colnames(m) %in% Batch1, "B1", "B2"), levels = c("B1", "B2")),
                   row.names = colnames(m))
  invisible(assert_full_rank(~ batch + condition, cd))
  d <- DESeqDataSetFromMatrix(m, cd, design = ~ batch + condition)
  d$condition <- relevel(d$condition, ref = "Susceptible.0"); DESeq(d, quiet = TRUE)
}
cond <- factor(sub("\\.[ABC]$", "", colnames(m)), levels = lev)
stopifnot(nrow(m) == 26169, !anyNA(cond))
dds <- mk_dds(cond)
canon <- read.csv(file.path(out, "DESeq2_all_gene_results.csv"))
v <- fit_contrast(dds, "Rpv12.0", "Susceptible.0", alpha, lfc_threshold, fsos_threshold)
cc <- canon[canon$genotype == "Rpv12" & canon$timing == 0, ]; cc <- cc[match(v$gene, cc$gene), ]
stopifnot(max(abs(v$log2FC_apeglm - cc$log2FC_apeglm)) < 1e-6, sum(v$DE_primary != cc$DE_primary) == 0)   # canonical fit reproduced

sets <- function(r) { ok <- !is.na(r$padj_zero_null)
  list(up = r$gene[ok & r$DE_primary & r$log2FC_apeglm > 0], down = r$gene[ok & r$DE_primary & r$log2FC_apeglm < 0], tested = r$gene[ok]) }
ov <- function(A, B, label_a, label_b, fit) {
  U <- intersect(A$tested, B$tested); res <- list()
  for (da in c("up", "down")) for (db in c("up", "down")) {
    x <- intersect(A[[da]], U); y <- intersect(B[[db]], U); k <- length(intersect(x, y))
    tab <- matrix(c(k, length(x) - k, length(y) - k, length(U) - length(union(x, y))), 2)
    f <- fisher.test(tab, alternative = "greater")
    res[[length(res) + 1]] <- data.frame(fit = fit, set_A = paste(label_a, da), set_B = paste(label_b, db),
      same_direction = da == db, n_A = length(x), n_B = length(y), overlap = k, universe = length(U),
      jaccard = round(k / length(union(x, y)), 4), expected = round(length(x) * length(y) / length(U), 1),
      odds_ratio = round(unname(f$estimate), 3), p_fisher_greater = f$p.value)
  }
  do.call(rbind, res)
}
G0 <- c(Rpv12 = "Rpv12.0", `Rpv12+1` = "Rpv12.1.0", `Rpv12+1+3` = "Rpv12.1.3.0")
run_fit <- function(d, ref0, fit) {
  S <- lapply(G0, function(g) sets(fit_contrast(d, g, ref0, alpha, lfc_threshold, fsos_threshold)))
  T24 <- sets(fit_contrast(d, "Susceptible.24", ref0, alpha, lfc_threshold, fsos_threshold))
  T6 <- if ("Susceptible.6" %in% levels(d$condition)) sets(fit_contrast(d, "Susceptible.6", ref0, alpha, lfc_threshold, fsos_threshold)) else NULL
  r <- do.call(rbind, lapply(names(G0), function(g) ov(S[[g]], T24, paste(g, "0 hpi vs susceptible 0 hpi"), "susceptible 24 vs 0 hpi", fit)))
  if (!is.null(T6)) r <- rbind(r, do.call(rbind, lapply(names(G0), function(g) ov(S[[g]], T6, paste(g, "0 hpi vs susceptible 0 hpi"), "susceptible 6 vs 0 hpi", fit))))
  r
}
res <- run_fit(dds, "Susceptible.0", "main (labels; susceptible 0 hpi = A, B, C)")

## (5) reference composition: susceptible 0 hpi replicate B as its own level
cond2 <- as.character(cond); cond2[colnames(m) == "Susceptible.0.B"] <- "Susceptible.0B"
cond2 <- factor(cond2, levels = c(lev, "Susceptible.0B"))
dds2 <- mk_dds(cond2)
res <- rbind(res, run_fit(dds2, "Susceptible.0", "sensitivity: susceptible 0 hpi reference = A, C"))
res <- rbind(res, run_fit(dds2, "Susceptible.0B", "sensitivity: susceptible 0 hpi reference = B only (n = 1)"))
res$fdr_bh <- p.adjust(res$p_fisher_greater, "BH")

## (4) reference-free: DEGs between each resistant genotype at 0 hpi and the susceptible control at 0, 6, 24 hpi
nde <- do.call(rbind, lapply(names(G0), function(g) do.call(rbind, lapply(c(0, 6, 24), function(t) {
  r <- fit_contrast(dds, G0[[g]], paste0("Susceptible.", t), alpha, lfc_threshold, fsos_threshold)
  data.frame(genotype_0hpi = g, susceptible_hpi = t, n_DE = sum(r$DE_primary, na.rm = TRUE),
             up = sum(r$DE_primary & r$log2FC_apeglm > 0, na.rm = TRUE), down = sum(r$DE_primary & r$log2FC_apeglm < 0, na.rm = TRUE)) }))))

write.csv(res, file.path(out, "overlap_susceptible24_vs_resistant0.csv"), row.names = FALSE)
write.csv(nde, file.path(out, "DEGs_resistant0_vs_susceptible_each_time.csv"), row.names = FALSE)
options(width = 250)
print(res[, c("fit", "set_A", "set_B", "n_A", "n_B", "overlap", "expected", "jaccard", "odds_ratio", "p_fisher_greater", "fdr_bh")], row.names = FALSE)
print(nde, row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "overlap_susceptible24_vs_resistant0_sessionInfo.txt"))
