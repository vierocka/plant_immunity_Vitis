## Per-library DegNorm coverage. DegNorm::read_coverage_batch fails for a single BAM (rownames on vectors), so its
## internal steps are reproduced here unchanged (DegNorm 1.22.0: .gtf_parse -> read_coverage -> RLE to vector);
## libraries are combined later by rbind per gene, as read_coverage_batch does. GTF: the 8,097 genes with >=500 reads
## in all 36 libraries (memory limit for 36 libraries x 26,169 genes on a 30 GB machine). Coverage stored as integer.
suppressMessages(library(DegNorm)); a <- commandArgs(TRUE); id <- a[1]; bam <- a[2]; out <- a[3]; gtf <- a[4]
all_genes <- DegNorm:::.gtf_parse(gtf)
res <- DegNorm:::read_coverage(bam, all_genes, 4)
cnt <- do.call(rbind, lapply(res, `[[`, 2))
rle <- lapply(res, `[[`, 1); rle <- rle[lengths(rle) > 0]
vec <- do.call(c, lapply(rle, function(i) lapply(i, as.vector)))
cov <- lapply(vec, function(v) matrix(as.integer(v), nrow = 1, dimnames = list(id, NULL)))
saveRDS(list(coverage = cov, counts = cnt), file.path(out, paste0(id, ".rds")))
cat(id, length(cov), "genes; counts dim", dim(cnt), "; total", sum(cnt), "\n"); print(head(cnt, 3))
