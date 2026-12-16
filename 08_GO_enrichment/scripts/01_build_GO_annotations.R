#!/usr/bin/env Rscript
###############################################################################
# 08_GO_enrichment / 01_build_GO_annotations.R   (2026-12-07; BMC revision, Reviewer 2 major point on GO/KEGG)
#
# Builds three gene -> GO Biological Process (BP) maps for the 26,169 expressed PN40024 v4 genes:
#   TAIR_GAF     : closest Arabidopsis homolog (data_files/..._TAIR10ids.csv, column locus_tag) -> GOC TAIR GAF
#                  (../reference/Arabidopsis_GO/tair.gaf.gz, GAF 2.2, generated 2026-05-21).
#   STRING_Athal : same homolog -> STRING v12.0 Arabidopsis (3702) GO BP annotation (protein.enrichment.terms).
#   STRING_Vitis : native grapevine annotation. v4 gene -> UniProt accession (06_PCNWA/string-db/results/
#                  26169genes_conversions_gene_protein_IDs.tsv) -> STRING v12.0 Vitis (29760) protein -> GO BP.
#
# GAF parsing (differs from the earlier Froussios/Chitarrini GO scripts, which read column 2 only):
#   - In GAF 2.2 from GOC, rows with DB = "TAIR" (47,548; mostly IBA) carry "locus:NNNN" in column 2, and most of
#     them have a gene symbol, not the AGI, in column 3. Reading column 2 only drops them.
#   - AGI taken from columns 2, 3 or 11 (synonyms); if absent, via the row's UniProtKB accession (column 11) mapped
#     to an AGI (UniProt-AGI pairs from GAF rows carrying both, plus STRING 3702 aliases). Accessions mapping to
#     more than one AGI are not used.
#   - Kept: aspect P; qualifier without "NOT"; evidence code not "ND" (ND = no biological data, root-term only).
# STRING term files list each protein's terms; topGO propagates to ancestors with GO.db either way.
#
# Outputs (results/annotations/):
#   gene2GO_BP_<source>.tsv  (gene, GO.ID; one row per pair)    annotation_coverage.csv
# Run from plant_immunity_Vitis/:  Rscript 08_GO_enrichment/scripts/01_build_GO_annotations.R
###############################################################################
suppressPackageStartupMessages(library(data.table))

gaf_f   <- "../reference/Arabidopsis_GO/tair.gaf.gz"
ids_f   <- "data_files/26169genes_with_AthalHomologs_allIDs_exprPatterns_TAIR10ids.csv"
conv_f  <- "06_PCNWA/string-db/results/26169genes_conversions_gene_protein_IDs.tsv"
sdir    <- "06_PCNWA/string-db/raw_data"
outd    <- "08_GO_enrichment/results/annotations"
dir.create(outd, recursive = TRUE, showWarnings = FALSE)
AGI <- "AT[1-5CM]G[0-9]{5}"
BP  <- "Biological Process (Gene Ontology)"

ids <- fread(ids_f)
stopifnot(nrow(ids) == 26169L, !anyDuplicated(ids$PN40024_genotype_ENSMBL_ID))
ids[, agi := toupper(trimws(locus_tag))]
ids[!grepl(paste0("^", AGI, "$"), agi), agi := NA_character_]
v2a <- ids[!is.na(agi), .(gene = PN40024_genotype_ENSMBL_ID, agi)]

## ---- STRING aliases --------------------------------------------------------
rd_alias <- function(f) setnames(fread(cmd = paste("zcat", f), sep = "\t", quote = "", header = FALSE, skip = 1),
                                 c("sid", "alias", "source"))
rd_terms <- function(f) { x <- fread(cmd = paste("zcat", f), sep = "\t", quote = "", header = FALSE, skip = 1)
  setnames(x, c("sid", "category", "term", "description"))[category == BP & grepl("^GO:", term), .(sid, GO.ID = term)] }
al_at <- rd_alias(file.path(sdir, "3702.protein.aliases.v12.0.txt.gz"))
al_vv <- rd_alias(file.path(sdir, "29760.protein.aliases.v12.0.txt.gz"))
## ---- 1. TAIR GAF (shared parser; same code used by the _v2 Froussios/Chitarrini GO scripts) ----------
source("08_GO_enrichment/scripts/tair_gaf_parser.R")
gp <- read_tair_gaf_bp(gaf_f, file.path(sdir, "3702.protein.aliases.v12.0.txt.gz"))
naive <- attr(gp, "naive")
s_agi <- unique(al_at[grepl(paste0("^", AGI, "$"), alias), .(sid, agi = alias)])
tair <- unique(merge(v2a, unique(gp[, .(agi, GO.ID)]), by = "agi", allow.cartesian = TRUE)[, .(gene, GO.ID)])

## ---- 2. STRING Arabidopsis via homolog ----------------------------------------
t_at <- rd_terms(file.path(sdir, "3702.protein.enrichment.terms.v12.0.txt.gz"))
at_go <- unique(merge(s_agi, t_at, by = "sid", allow.cartesian = TRUE)[, .(agi, GO.ID)])
s_at <- unique(merge(v2a, at_go, by = "agi", allow.cartesian = TRUE)[, .(gene, GO.ID)])

## ---- 3. STRING Vitis native -----------------------------------------------------
conv <- fread(conv_f)
stopifnot(nrow(conv) == 26169L, setequal(conv$ENSMBL_geneID, ids$PN40024_genotype_ENSMBL_ID))
s_up_vv <- unique(al_vv[source %in% c("UniProt_AC", "Uniprot"), .(sid, up = alias)])
v2s <- unique(merge(conv[Uniprot_proteinID != "", .(gene = ENSMBL_geneID, up = Uniprot_proteinID)], s_up_vv, by = "up"))
stopifnot(!anyDuplicated(v2s$gene))                                 # one STRING protein per v4 gene
t_vv <- rd_terms(file.path(sdir, "29760.protein.enrichment.terms.v12.0.txt.gz"))
s_vv <- unique(merge(v2s, t_vv, by = "sid", allow.cartesian = TRUE)[, .(gene, GO.ID)])

## ---- write + coverage -------------------------------------------------------------
maps <- list(TAIR_GAF = tair, STRING_Athal = s_at, STRING_Vitis = s_vv)
for (s in names(maps)) fwrite(maps[[s]][order(gene, GO.ID)], file.path(outd, sprintf("gene2GO_BP_%s.tsv", s)), sep = "\t")
de_all <- fread("02_Normalization_and_DGEA/DESeq2_classic/results/DE_deseq2_NB_BE_model_9459genes.csv", header = FALSE)[[1]]   # no header row
stopifnot(length(unique(de_all)) == 9459L)
cov <- rbind(
  data.table(source = "TAIR_GAF_column2_only (earlier scripts)", genes_annotated = uniqueN(merge(v2a, naive, by = "agi")$gene),
             DEGs_annotated = uniqueN(merge(v2a[gene %in% de_all], naive, by = "agi")$gene), gene_GO_pairs = NA_integer_),
  rbindlist(lapply(names(maps), function(s) data.table(source = s, genes_annotated = uniqueN(maps[[s]]$gene),
             DEGs_annotated = uniqueN(maps[[s]][gene %in% de_all, gene]), gene_GO_pairs = nrow(maps[[s]])))))
cov[, `:=`(genes_total = 26169L, pct_genes = round(100 * genes_annotated / 26169, 1),
           DEGs_total = 9459L, pct_DEGs = round(100 * DEGs_annotated / 9459, 1))]
extra <- data.table(source = c("v4 genes with Arabidopsis homolog (locus_tag)", "v4 genes mapped to a STRING Vitis protein"),
                    genes_annotated = c(nrow(v2a), nrow(v2s)))
print(cov); print(extra)
fwrite(rbind(cov, extra, fill = TRUE), file.path(outd, "annotation_coverage.csv"))
writeLines(capture.output(sessionInfo()), file.path(outd, "sessionInfo_01.txt"))
