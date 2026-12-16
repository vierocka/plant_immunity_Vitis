###############################################################################
# tair_gaf_parser.R  (2026-12-07) - shared helper: TAIR GAF 2.2 -> AGI x GO Biological Process pairs.
#
# Why: in the GOC GAF 2.2, rows from DB "TAIR" (47,548 in the 2026-05-21 file; mostly IBA) carry "locus:NNNN" in
# column 2 and mostly a gene symbol in column 3, not the AGI. Reading column 2 only (Froussios GO, Chitarrini GO /
# ST8-ST9 GO sheet, before 2026-12-07) drops these rows.
# Rule: AGI from columns 2, 3 or 11 (synonyms); otherwise via the row's UniProtKB accession (column 11) mapped to an
# AGI (pairs from GAF rows carrying both, plus STRING v12 3702 aliases); accessions mapping to > 1 AGI are not used.
# Kept: aspect P, no "NOT" qualifier, evidence code not ND (ND = no biological data; root-term placeholder).
#
# Usage: source("08_GO_enrichment/scripts/tair_gaf_parser.R")   (paths relative to plant_immunity_Vitis/)
#        bp <- read_tair_gaf_bp()            # data.table(agi, GO.ID), unique pairs
#        attr(bp, "naive") holds the column-2-only result of the same filters, for comparison.
###############################################################################
read_tair_gaf_bp <- function(gaf_f   = "../reference/Arabidopsis_GO/tair.gaf.gz",
                             alias_f = "06_PCNWA/string-db/raw_data/3702.protein.aliases.v12.0.txt.gz",
                             verbose = TRUE) {
  stopifnot(requireNamespace("data.table", quietly = TRUE), file.exists(gaf_f), file.exists(alias_f))
  `:=` <- data.table::`:=`; .N <- NULL
  AGI <- "AT[1-5CM]G[0-9]{5}"
  al <- data.table::setnames(data.table::fread(cmd = paste("zcat", shQuote(alias_f)), sep = "\t", quote = "",
                                               header = FALSE, skip = 1), c("sid", "alias", "source"))
  s_agi <- unique(al[grepl(paste0("^", AGI, "$"), alias), list(sid, agi = alias)])
  s_up  <- unique(al[source %in% c("UniProt_AC", "Uniprot"), list(sid, up = alias)])
  g <- data.table::fread(cmd = paste("zcat", shQuote(gaf_f), "| grep -v '^!'"), sep = "\t", header = FALSE, quote = "")
  g[, row := .I]
  ext <- function(s, p) regmatches(s, gregexpr(p, s))
  g[, agis := lapply(ext(toupper(paste(V2, V3, V11, sep = "|")), AGI), unique)]
  g[, ups := lapply(ext(V11, "UniProtKB:[A-Z0-9]+"), function(z) unique(sub("UniProtKB:", "", z)))]
  um <- unique(rbind(
    g[lengths(agis) == 1 & lengths(ups) > 0, list(up = unlist(ups), agi = agis[[1]]), by = row][, list(up, agi)],
    unique(merge(s_up, s_agi, by = "sid")[, list(up, agi)])))
  um <- um[up %in% um[, .N, by = up][N == 1, up]]
  rec <- merge(g[lengths(agis) == 0, list(up = unlist(ups)), by = row], um, by = "up")[, list(row, agi)]
  g_long <- unique(rbind(g[lengths(agis) > 0, list(agi = unlist(agis)), by = row], rec))
  keep <- g[V9 == "P" & !grepl("NOT", V4) & V7 != "ND"]
  bp <- unique(merge(keep[, list(row, GO.ID = V5)], g_long, by = "row")[, list(agi, GO.ID)])
  naive <- unique(keep[grepl(paste0("^", AGI, "$"), V2), list(agi = V2, GO.ID = V5)])
  if (verbose) message(sprintf("TAIR GAF: %d rows, %d without AGI after recovery; BP pairs %d on %d AGIs (column-2-only: %d on %d)",
                               nrow(g), nrow(g) - data.table::uniqueN(g_long$row), nrow(bp), data.table::uniqueN(bp$agi),
                               nrow(naive), data.table::uniqueN(naive$agi)))
  data.table::setattr(bp, "naive", naive)
  bp
}
