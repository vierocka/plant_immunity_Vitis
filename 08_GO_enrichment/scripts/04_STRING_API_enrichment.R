#!/usr/bin/env Rscript
###############################################################################
# 08_GO_enrichment / 04_STRING_API_enrichment.R   (2026-12-07)
#
# STRING v12.0 functional enrichment (Szklarczyk et al. 2023) of the same 63 gene sets as 02_topGO_enrichment.R,
# via the documented REST endpoint https://version-12-0.string-db.org/api/json/enrichment (the endpoint wrapped by
# the STRINGdb R package's get_enrichment; called directly here so that a custom background can be passed).
#   species = 29760 (Vitis vinifera); identifiers = STRING proteins of the set's DE genes
#   background_string_identifiers = STRING proteins of the set's universe genes (expressed/tested genes), not the
#   whole genome (whole-genome background inflates enrichment for any expressed-gene set).
# Unit = STRING protein (v4 gene -> UniProt -> STRING; 24,344 of 26,169 genes; genes sharing one protein count once).
# STRING tests each category separately (GO Process/Function/Component, KEGG, Reactome, Pfam, InterPro, SMART,
# UniProt keywords, COMPARTMENTS, local network clusters, ...): one-sided Fisher (hypergeometric) test, BH-FDR
# within category; the API returns terms with FDR < 0.05 only.
# Only gene identifiers are sent (public PN40024/STRING IDs).
# Outputs (results/STRING_API/): STRING_enrichment_all_sets.tsv, run_summary.csv, raw/<family>__<set>__<dir>.json
# Run from plant_immunity_Vitis/:  Rscript 08_GO_enrichment/scripts/04_STRING_API_enrichment.R
###############################################################################
suppressPackageStartupMessages({ library(data.table); library(httr); library(jsonlite) })
outd <- "08_GO_enrichment/results/STRING_API"
dir.create(file.path(outd, "raw"), recursive = TRUE, showWarnings = FALSE)
api <- "https://version-12-0.string-db.org/api/json/enrichment"
caller <- "plant_immunity_Vitis_GO_enrichment"

## gene sets: block of 02_topGO_enrichment.R evaluated verbatim
src <- readLines("08_GO_enrichment/scripts/02_topGO_enrichment.R")
a <- grep("^## ---- gene sets", src); b <- grep("^## ---- topGO", src); stopifnot(length(a) == 1, length(b) == 1)
outd_keep <- outd; outd <- tempdir(); eval(parse(text = src[(a + 1):(b - 1)])); outd <- outd_keep
stopifnot(length(sets) == 63L)

## v4 gene -> STRING protein
conv <- fread("06_PCNWA/string-db/results/26169genes_conversions_gene_protein_IDs.tsv")
al <- setnames(fread(cmd = "zcat 06_PCNWA/string-db/raw_data/29760.protein.aliases.v12.0.txt.gz", sep = "\t", quote = "",
                     header = FALSE, skip = 1), c("sid", "alias", "source"))
v2s <- unique(merge(conv[Uniprot_proteinID != "", .(gene = ENSMBL_geneID, up = Uniprot_proteinID)],
                    unique(al[source %in% c("UniProt_AC", "Uniprot"), .(sid, up = alias)]), by = "up"))
stopifnot(!anyDuplicated(v2s$gene)); g2s <- setNames(v2s$sid, v2s$gene)
fwrite(v2s[, .(gene, uniprot = up, string_id = sid)], file.path(outd, "gene_to_STRING_protein.tsv"), sep = "\t")

ver <- fromJSON(content(POST("https://version-12-0.string-db.org/api/json/version"), "text"))
stopifnot(ver$string_version == "12.0")

call_api <- function(ids, bg, tries = 4) {
  for (k in seq_len(tries)) {
    r <- try(POST(api, body = list(identifiers = paste(ids, collapse = "%0d"), background_string_identifiers = paste(bg, collapse = "%0d"),
                                   species = "29760", caller_identity = caller), encode = "form", timeout(600)), silent = TRUE)
    if (!inherits(r, "try-error") && status_code(r) == 200) return(content(r, "text", encoding = "UTF-8"))
    Sys.sleep(10 * k) }
  stop("STRING API failed: ", if (inherits(r, "try-error")) r else status_code(r))
}
out <- list(); summ <- list()
for (i in seq_along(sets)) {
  s <- sets[[i]]; tag <- sprintf("%s__%s__%s", s$family, s$set, s$dir)
  ids <- unique(na.omit(g2s[s$de])); bg <- unique(na.omit(g2s[s$uni]))
  stopifnot(all(ids %in% bg))
  rf <- file.path(outd, "raw", paste0(tag, ".json"))
  if (!file.exists(rf)) { writeLines(call_api(ids, bg), rf); Sys.sleep(1.5) }
  x <- fromJSON(readLines(rf, warn = FALSE))
  n <- NROW(x)
  if (n) { x <- as.data.table(x); x[, inputGenes := vapply(inputGenes, paste, "", collapse = ";")]
    x[, preferredNames := vapply(preferredNames, paste, "", collapse = ";")]
    out[[tag]] <- cbind(data.table(family = s$family, set = s$set, direction = s$dir, n_proteins = length(ids), n_background = length(bg)), x) }
  summ[[tag]] <- data.table(family = s$family, set = s$set, direction = s$dir, n_genes = length(s$de), n_proteins = length(ids),
                            n_background = length(bg), n_terms_FDR05 = n)
  cat(sprintf("[%2d/63] %-55s proteins %5d  bg %5d  terms %d\n", i, tag, length(ids), length(bg), n))
}
res <- rbindlist(out, fill = TRUE); sm <- rbindlist(summ)
bycat <- dcast(res[, .N, by = .(family, set, direction, category)], family + set + direction ~ category, value.var = "N", fill = 0)
sm <- merge(sm, bycat, by = c("family", "set", "direction"), all.x = TRUE)
fwrite(res, file.path(outd, "STRING_enrichment_all_sets.tsv"), sep = "\t")
fwrite(sm, file.path(outd, "run_summary.csv"))
writeLines(c(sprintf("STRING API %s, queried %s", ver$string_version, format(Sys.time(), "%Y-%m-%d %H:%M %Z")),
             capture.output(sessionInfo())), file.path(outd, "sessionInfo_04.txt"))
print(sm, nrows = 100)
