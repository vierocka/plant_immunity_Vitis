## Low-count filter check (BMC revision, reviewer question on the >=15 total-read filter). 2026-12-08.
## Input: data_files/RawCounts.csv (35,134 genes x 36 libraries), data_files/sample_metadata.csv.
## Output: low_count_filter_check/{filter_bins_summary.csv, condition_specific_low_count_genes.csv}
suppressMessages(library(data.table))
rc <- fread("data_files/RawCounts.csv"); m <- as.matrix(rc[,-1]); rownames(m) <- rc$geneID
md <- fread("data_files/sample_metadata.csv"); stopifnot(identical(md$sample_id, colnames(m)))
sf <- { f <- m[rowSums(m) >= 15,]; lg <- log(f); lg[is.infinite(lg)] <- NA
        apply(f, 2, function(x) exp(median((log(x) - rowMeans(log(f)))[x > 0 & is.finite(rowMeans(log(f)))]))) }  # DESeq2 median-of-ratios
nm <- t(t(m) / sf)
rs <- rowSums(m); ndet <- rowSums(m > 0)
maxshare <- apply(nm, 1, max) / pmax(rowSums(nm), 1e-12)
cond <- paste(md$genotype, md$time, sep = "_")
det_by <- function(f) sapply(split(seq_along(f), f), function(i) rowSums(m[, i, drop = FALSE] > 0))
dc <- det_by(cond); dg <- det_by(md$genotype); dt <- det_by(md$time); db <- det_by(md$batch)
## per-condition: max number of replicates detected in any condition
maxrep <- apply(dc, 1, max)
bin <- cut(rs, c(-Inf, 0, 9, 14, 19, 50, Inf), labels = c("0", "1-9", "10-14", "15-19", "20-50", ">50"))
one_lev <- function(d) rowSums(d > 0) == 1
tab <- data.table(bin, rs, ndet, maxshare, maxrep, only1cond = one_lev(dc), only1geno = one_lev(dg),
                  only1time = one_lev(dt), only1batch = one_lev(db))
summ <- tab[, .(genes = .N,
  detected_in_1_library = sum(ndet == 1),
  detected_in_le3_libraries = sum(ndet <= 3),
  never_2plus_reps_in_any_condition = sum(maxrep <= 1),
  one_library_ge50pct_of_reads = sum(maxshare >= 0.5),
  one_library_ge90pct_of_reads = sum(maxshare >= 0.9),
  only_one_condition = sum(only1cond), only_one_genotype = sum(only1geno),
  only_one_time = sum(only1time), only_one_batch = sum(only1batch)), by = bin][order(bin)]
## cumulative views for the three cut-offs
cum <- rbindlist(lapply(c(10, 15, 20), function(k) tab[rs >= k, .(bin = paste0("total>=", k), genes = .N,
  detected_in_1_library = sum(ndet == 1), detected_in_le3_libraries = sum(ndet <= 3),
  never_2plus_reps_in_any_condition = sum(maxrep <= 1),
  one_library_ge50pct_of_reads = sum(maxshare >= 0.5), one_library_ge90pct_of_reads = sum(maxshare >= 0.9),
  only_one_condition = sum(only1cond), only_one_genotype = sum(only1geno),
  only_one_time = sum(only1time), only_one_batch = sum(only1batch))]))
out <- rbind(summ[, bin := as.character(bin)], cum)
print(out)
fwrite(out, "01_QC_and_Filtering/low_count_filter_check/filter_bins_summary.csv")
## which conditions/genotypes/batches carry the single-level genes among 10-50 reads
low <- rs >= 10 & rs <= 50
lv <- function(d, keep) { x <- d[keep & one_lev(d), , drop = FALSE]; table(colnames(d)[apply(x > 0, 1, which)]) }
cat("\nGenes with total 10-50 reads detected in only one genotype:\n"); print(lv(dg, low))
cat("only one time point:\n"); print(lv(dt, low))
cat("only one batch:\n"); print(lv(db, low))
cat("only one condition:\n"); print(lv(dc, low))
## expected by chance: batch sizes
cat("\nlibraries per batch:\n"); print(table(md$batch))
## genes with all 3 replicates of exactly one condition detected and nothing elsewhere (condition-specific, consistent)
cs <- which(rs >= 10 & one_lev(dc) & maxrep == 3)
fwrite(data.table(gene = names(rs)[cs], total = rs[cs], condition = colnames(dc)[apply(dc[cs, , drop = FALSE] > 0, 1, which)]),
       "01_QC_and_Filtering/low_count_filter_check/condition_specific_low_count_genes.csv")
cat("\nGenes (total>=10) detected in all 3 replicates of exactly one condition and nowhere else:", length(cs), "\n")
## DE genes in the bins
de <- fread("02_Normalization_and_DGEA/DESeq2_classic/results/DE_deseq2_NB_BE_model_9459genes.csv", header = FALSE)[[1]]
cat("DE genes by bin:\n"); print(table(bin[names(rs) %in% de]))
