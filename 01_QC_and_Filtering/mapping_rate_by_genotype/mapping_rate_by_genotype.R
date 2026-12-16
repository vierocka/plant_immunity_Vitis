## R1.6: do mapping rates differ by genotype? STAR Log.final.out (STARmap1, 2023), 36 libraries. BMC revision 2026-12-09.
## Library ID: plant letter, genotype digit (1 Rpv12, 2 Rpv12+1, 3 Rpv12+1+3, 4 Susceptible), time digit (1=0, 2=6, 4=24 hpi);
## C11/C12 labels swapped (C11 = 6 hpi). Test: linear model of each metric on genotype + time + batch, F test for genotype
## (likelihood-ratio of nested lm); Kruskal-Wallis on genotype as a check.
suppressMessages(library(data.table))
s <- fread("01_QC_and_Filtering/mapping_rate_by_genotype/STAR_log_stats.csv", header = FALSE,
           col.names = c("lib", "input_pairs", "unique_pct", "multi_pct", "unmapped_short_pct", "mismatch_pct"))
gm <- c(`1` = "Rpv12", `2` = "Rpv12+1", `3` = "Rpv12+1+3", `4` = "Susceptible"); tm <- c(`1` = 0, `2` = 6, `4` = 24)
s[, genotype := gm[substr(lib, 2, 2)]][, time := tm[substr(lib, 3, 3)]][, plant := substr(lib, 1, 1)]
s[lib == "C11", time := 6][lib == "C12", time := 0]
md <- fread("data_files/sample_metadata.csv"); md[, plant := c("A", "B", "C")[replicate]]
s <- merge(s, md[, .(genotype, time, plant, batch)], by = c("genotype", "time", "plant")); stopifnot(nrow(s) == 36)
res <- rbindlist(lapply(c("unique_pct", "multi_pct", "unmapped_short_pct", "mismatch_pct"), function(v) {
  f1 <- lm(get(v) ~ factor(time) + batch + genotype, s); f0 <- lm(get(v) ~ factor(time) + batch, s)
  a <- anova(f0, f1); b <- s[, .(m = mean(get(v))), by = genotype]
  data.table(metric = v, F_genotype = a$F[2], p_genotype_adj_time_batch = a$`Pr(>F)`[2],
             p_kruskal_genotype = kruskal.test(s[[v]], s$genotype)$p.value,
             p_batch = anova(lm(get(v) ~ factor(time) + genotype, s), f1)$`Pr(>F)`[2],
             means = paste(sprintf("%s %.2f", b$genotype, b$m), collapse = "; ")) }))
res[, FDR_genotype := p.adjust(p_genotype_adj_time_batch, "BH")]
fwrite(s, "01_QC_and_Filtering/mapping_rate_by_genotype/STAR_stats_annotated.csv")
fwrite(res, "01_QC_and_Filtering/mapping_rate_by_genotype/mapping_rate_genotype_tests.csv")
options(width = 220); print(res[, .(metric, F_genotype = round(F_genotype, 2), p_genotype_adj_time_batch = signif(p_genotype_adj_time_batch, 2), FDR_genotype = signif(FDR_genotype, 2), p_kruskal = signif(p_kruskal_genotype, 2), p_batch = signif(p_batch, 2), means)])
print(s[, .(unique_min = min(unique_pct), unique_max = max(unique_pct)), by = .(genotype)])
