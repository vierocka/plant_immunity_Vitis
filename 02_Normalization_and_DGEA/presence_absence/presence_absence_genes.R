## Genotype presence/absence genes (BMC revision, 2026-12-08).
## Genes with zero reads in all 9 libraries of one or more genotypes, but >= 50 reads in total and detected in >= 5 of the
## 9 libraries of each genotype where present. Such genes are often not called DE by the DESeq2 Wald test (all-zero group:
## MLE log2FC diverges, SE inflates -> large p; Hauck-Donner-type behaviour). Reported as a separate list.
## Input: data_files/RawCounts.csv (2023 featureCounts read counts), sample_metadata.csv, DESeq2 9,459-gene DE list,
## 26169genes_with_AthalHomologs annotation. Output: presence_absence_genes.csv
suppressMessages(library(data.table))
rc <- fread("data_files/RawCounts.csv"); m <- as.matrix(rc[,-1]); rownames(m) <- rc$geneID
md <- fread("data_files/sample_metadata.csv"); stopifnot(identical(md$sample_id, colnames(m)))
G <- c("Rpv12","Rpv12+1","Rpv12+1+3","Susceptible")
det <- sapply(G, function(g) rowSums(m[, md$genotype == g] > 0))
sumg <- sapply(G, function(g) rowSums(m[, md$genotype == g]))
rs <- rowSums(m)
absent <- det == 0; present <- det >= 5
keep <- rowSums(absent) >= 1 & rowSums(absent | present) == 4 & rs >= 50
de <- fread("02_Normalization_and_DGEA/DESeq2_classic/results/DE_deseq2_NB_BE_model_9459genes.csv", header = FALSE)[[1]]
an <- fread("data_files/26169genes_with_AthalHomologs_allIDs_exprPatterns_TAIR10ids.csv")
k <- names(which(keep))
pt <- function(g, i) paste0(sapply(c(0,6,24), function(t) sum(m[i, md$genotype==g & md$time==t] > 0)), collapse="/")
out <- data.table(gene = k, total_reads = rs[k],
  present_in = apply(present[k,,drop=FALSE], 1, function(x) paste(G[x], collapse=", ")),
  absent_in  = apply(absent[k,,drop=FALSE], 1, function(x) paste(G[x], collapse=", ")),
  reads_per_genotype = apply(sumg[k,,drop=FALSE], 1, paste, collapse="/"),
  libs_detected_0_6_24hpi = sapply(k, function(i) paste(sapply(G, function(g) pt(g, i)), collapse=" | ")),
  called_DE = k %in% de)
out <- merge(out, an[, .(gene = PN40024_genotype_ENSMBL_ID, Chromosome, Start, Athal = Athal.common.NAme, AGI = locus_tag,
                         homolog = sub(" \\[Arabidopsis.*", "", Athaliana_TAIR10_homolog))], by = "gene", all.x = TRUE)
setorder(out, absent_in, -total_reads)
fwrite(out, "02_Normalization_and_DGEA/presence_absence/presence_absence_genes.csv")
cat("genes:", nrow(out), " called DE:", sum(out$called_DE), "\n"); print(table(out$absent_in))
