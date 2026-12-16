#!/usr/bin/env Rscript
###############################################################################
# GO_concordant_shared_genes_v2.R  (2026-12-07)
# v2 of the GO block "ADDED 2026-10-14" in DGEA_check_within_genotype_temporal.R (GO of the direction-concordant
# genes shared with Chitarrini et al. 2020; Additional file 13 / Table S8, sheet 5 "GO_concordant_genes").
# Only change: TAIR GAF parsing via the shared fixed parser 08_GO_enrichment/scripts/tair_gaf_parser.R.
# v1 read GAF column 2 only and dropped the 47,548 rows from DB "TAIR" (locus:NNNN; mostly IBA); v2 also excludes ND.
# Everything else (sets, universe, homolog map, topGO settings, output columns, filter) is copied from v1.
# Outputs (v1 files untouched):
#   02_Normalization_and_DGEA/Chitarrini_DE/results/DGEA_check_results/GO_BP_concordant_shared_genes_batch_model_v2.csv
#   02_Normalization_and_DGEA/Chitarrini_DE/results/DGEA_check_results/GO_BP_concordant_v1_vs_v2.csv
#   ../draft/Sections_by_VK/BMC_PlantBiology/Supplementary_tables/Additional_file_13_TableS8_v2.xlsx (sheet 5 replaced)
# Run from plant_immunity_Vitis/.
###############################################################################
suppressPackageStartupMessages(library(topGO))
own_dir <- "02_Normalization_and_DGEA/Chitarrini_DE/results/DGEA_check_results"
source("08_GO_enrichment/scripts/tair_gaf_parser.R")
bp <- read_tair_gaf_bp()                                        # data.table(agi, GO.ID)
at2go <- split(bp$GO.ID, bp$agi)
ids <- read.delim("data_files/26169genes_with_AthalHomologs_allIDs_exprPatterns_TAIR10ids.csv", check.names = FALSE)
ids <- ids[!duplicated(ids$PN40024_genotype_ENSMBL_ID) & toupper(ids$locus_tag) %in% names(at2go), ]
g2go <- lapply(at2go[toupper(ids$locus_tag)], unique) |> setNames(ids$PN40024_genotype_ENSMBL_ID)
rd <- function(f) read.csv(file.path(own_dir, f))
chit <- list(`6v0` = rd("chit_inoc12_v_mock0_all_genes.csv"), `24v0` = rd("chit_inoc24_v_mock0_all_genes.csv"))
ownA <- split(rd("own_Rpv12_temporal_contrasts_batch_models.csv"), ~ model_contrast)
own <- list(A_6v0 = ownA$condition_Rpv12.6_vs_Rpv12.0, A_24v0 = ownA$condition_Rpv12.24_vs_Rpv12.0,
  subset_6v0 = rd("own_Rpv12_6v0_all_genes.csv"))   # subset_6v0 = old 110-gene set, method cross-check
go_tab <- do.call(rbind, lapply(names(own), function(m) {
  o <- own[[m]]; ch <- chit[[sub(".*_", "", m)]]; U <- intersect(o$gene, ch$gene)
  sh <- intersect(o$gene[o$DE_primary], ch$gene[ch$DE_primary])
  conc <- sh[sign(setNames(o$log2FC_apeglm, o$gene)[sh]) == sign(setNames(ch$log2FC_apeglm, ch$gene)[sh])]
  gd <- new("topGOdata", ontology = "BP", allGenes = factor(as.integer(U %in% conc), 0:1) |> setNames(U),
    annot = annFUN.gene2GO, gene2GO = g2go, nodeSize = 10)
  rc <- runTest(gd, algorithm = "classic", statistic = "fisher"); rw <- runTest(gd, algorithm = "weight01", statistic = "fisher")
  t <- GenTable(gd, classic = rc, weight01 = rw, orderBy = "classic", topNodes = length(score(rc)), numChar = 80)
  t$classic <- as.numeric(sub("<", "", t$classic)); t$weight01 <- as.numeric(sub("<", "", t$weight01))
  t$FDR_classic <- p.adjust(t$classic, "BH")
  up <- conc[setNames(o$log2FC_apeglm, o$gene)[conc] > 0]
  t$pct_up <- sapply(t$GO.ID, function(go) { g <- intersect(genesInTerm(gd, go)[[1]], conc); round(100 * mean(g %in% up)) })
  cbind(set = m, n_concordant = length(conc), n_up = length(up), n_annotated = sum(conc %in% names(g2go)),
    t[t$FDR_classic < 0.05 | t$weight01 < 0.01, ]) }))
print(go_tab)
write.csv(go_tab, file.path(own_dir, "GO_BP_concordant_shared_genes_batch_model_v2.csv"), row.names = FALSE)

## v1 vs v2 comparison (term-level)
v1 <- read.csv(file.path(own_dir, "GO_BP_concordant_shared_genes_batch_model.csv"))
k <- c("set", "GO.ID", "Term")
cmp <- merge(v1[, c(k, "n_annotated", "Significant", "FDR_classic", "weight01")],
             go_tab[, c(k, "n_annotated", "Significant", "FDR_classic", "weight01")], by = k, all = TRUE, suffixes = c("_v1", "_v2"))
cmp$status <- ifelse(is.na(cmp$FDR_classic_v1), "new_in_v2", ifelse(is.na(cmp$FDR_classic_v2), "lost_in_v2", "both"))
cmp <- cmp[order(cmp$set, pmin(cmp$FDR_classic_v1, cmp$FDR_classic_v2, na.rm = TRUE)), ]
write.csv(cmp, file.path(own_dir, "GO_BP_concordant_v1_vs_v2.csv"), row.names = FALSE)
print(table(cmp$set, cmp$status))

## Additional file 13 (Table S8) v2: sheets 1-4 copied as text (same procedure as the 2026-10-16 rebuild), sheet 5 replaced
st_in  <- "../draft/Sections_by_VK/BMC_PlantBiology/Supplementary_tables/Additional_file_13_TableS8.xlsx"
st_out <- sub("\\.xlsx$", "_v2.xlsx", st_in)
sh <- readxl::excel_sheets(st_in); stopifnot(length(sh) == 5L, sh[5] == "GO_concordant_genes")
note <- function(txt, df) { h <- as.data.frame(matrix("", 2, ncol(df), dimnames = list(NULL, names(df))))
  h[1, 1] <- txt; rbind(h, setNames(as.data.frame(rbind(names(df))), names(df)), format(df, digits = 4, trim = TRUE)) }
s5 <- note(paste("GO biological-process enrichment of direction-concordant shared genes (closest Arabidopsis homolog,",
  "TAIR GAF; topGO Fisher; universe = genes tested in both studies). pct_up = share of term genes up in both studies.",
  "v2 (2026-12-07): GAF rows with TAIR locus identifiers (mostly IBA) are now mapped to their AGI; ND evidence excluded."), go_tab)
all <- lapply(seq_along(sh), function(i) if (i == 5) s5 else
  readxl::read_xlsx(st_in, sheet = i, col_names = FALSE, col_types = "text", .name_repair = "minimal"))
names(all) <- sh
writexl::write_xlsx(all, st_out, col_names = FALSE)
cat("wrote", st_out, "\n")
writeLines(capture.output(sessionInfo()), file.path(own_dir, "GO_concordant_v2_sessionInfo.txt"))
