#!/usr/bin/env Rscript
###############################################################################
# Chitarrini_DE / chitarrini_pathogen_vs_mocktime_enrichment_markers.R   (2026-12-10; BMC revision, VK request)
#
# Follows chitarrini_inoculation_vs_time_split.R (2026-12-08). Chitarrini et al. 2020 (one Rpv12 genotype, leaf discs
# cut 12 h before inoculation, kept in the dark; inoculated vs water-mock at each time point):
#   pathogen-specific part : inoculated X h vs mock X h (time-matched)     -> 19 DEGs (12 h), 78 DEGs (24 h)
#   mock-time part         : mock X h vs mock 0 h                          -> 2,678 DEGs (12 h), 1,589 DEGs (24 h); 2,636 / 1,554 of them tested in both studies
# Our Rpv12 temporal contrasts (6 vs 0 hpi, 24 vs 0 hpi; DESeq2 ~batch + condition, all 36 libraries, model A).
# DE = padj < 0.05 & |apeglm log2FC| > 1 (both studies; same as the split script).
#
# 1. Gene lists: the 19 / 78 pathogen-specific genes and their overlap with our Rpv12 DEGs (7 at 6 h/12 h; 29 at 24 h,
#    7 of them same direction), with homolog names and the matching mock-time and own log2FC.
# 2. Enrichment of these sets and of the mock-time sets (and of the own-vs-mock concordant overlaps), all / up / down,
#    with the settings of 08_GO_enrichment (same annotations, same tests):
#    topGO (TAIR_GAF, STRING_Athal, STRING_Vitis; Fisher, nodeSize 10, classic BH-FDR and weight01; sets with < 10
#    annotated genes skipped); STRING v12 REST API (species 29760, background = universe proteins; FDR < 0.05 returned);
#    KEGG (vvi and ath routes, existing snapshots in 08_GO_enrichment/results/KEGG; clusterProfiler::enricher, BH,
#    minGSSize 10, maxGSSize 500; gene level).
#    Universe: genes with non-NA padj in the Chitarrini contrast (own+Chitarrini: in both), restricted to the 26,169
#    genes covered by the project annotations; Chitarrini DEGs outside the 26,169 are counted, not annotated.
# 3. Marker panels (closest Arabidopsis homolog, data_files/..._TAIR10ids.csv): clock, wound/JA, touch/rapid stress,
#    DAMP-related, starvation/dark, senescence, hypoxia/water, basal defence ("readiness"), CHS/STS family.
#    Direction in Chitarrini mock-time, Chitarrini pathogen-specific and own Rpv12 temporal contrasts.
# Outputs: results/pathogen_specific_mock_time_markers/
# Run from plant_immunity_Vitis/:  Rscript 02_Normalization_and_DGEA/Chitarrini_DE/scripts/chitarrini_pathogen_vs_mocktime_enrichment_markers.R
###############################################################################
suppressPackageStartupMessages({ library(data.table); library(topGO); library(parallel); library(httr); library(jsonlite)
  library(clusterProfiler) })
cd  <- "02_Normalization_and_DGEA/Chitarrini_DE/results"
od  <- file.path(cd, "pathogen_specific_mock_time_markers"); dir.create(file.path(od, "STRING_raw"), recursive = TRUE, showWarnings = FALSE)
sp  <- file.path(cd, "inoculation_vs_time_split")

## ---- data --------------------------------------------------------------------------
chit <- lapply(c(p12 = "inoc12_v_mock12", p24 = "inoc24_v_mock24", m12 = "mock12_v_mock0", m24 = "mock24_v_mock0"),
               function(n) fread(file.path(sp, paste0("chit_", n, ".csv"))))
own0 <- fread(file.path(cd, "DGEA_check_results/own_Rpv12_temporal_contrasts_batch_models.csv"))
own  <- list(o6 = own0[model_contrast == "condition_Rpv12.6_vs_Rpv12.0"], o24 = own0[model_contrast == "condition_Rpv12.24_vs_Rpv12.0"])
for (n in names(own)) setnames(own[[n]], c("log2FC_apeglm", "DE_primary"), c("lfc", "DE"))
stopifnot(chit$p12[DE == TRUE, .N] == 19, chit$p24[DE == TRUE, .N] == 78, chit$m12[DE == TRUE, .N] == 2678, chit$m24[DE == TRUE, .N] == 1589)
ids <- fread("data_files/26169genes_with_AthalHomologs_allIDs_exprPatterns_TAIR10ids.csv")
ann_tab <- ids[, .(gene = PN40024_genotype_ENSMBL_ID, AGI = toupper(locus_tag), symbol = Athal.common.NAme,
                   homolog_desc = sub(" \\[Arabidopsis thaliana\\]$", "", sub("^[^ ]+ ", "", Athaliana_TAIR10_homolog)), identity_pct = homology)]
annot_pool <- ann_tab$gene                                                    # 26,169 genes with project annotations
tested <- function(x) x[!is.na(padj), gene]
deg <- function(x, dir = "all") x[DE == TRUE & (dir == "all" | (dir == "up" & lfc > 0) | (dir == "down" & lfc < 0)), gene]

## ---- 1. gene lists -------------------------------------------------------------------
lst <- function(pk, mk, ok, lab) {
  p <- chit[[pk]][DE == TRUE, .(gene, chit_path_lfc = round(lfc, 2), chit_path_padj = signif(padj, 3))]
  p <- merge(p, chit[[mk]][, .(gene, chit_mocktime_lfc = round(lfc, 2), chit_mocktime_DE = DE)], by = "gene", all.x = TRUE)
  p <- merge(p, own[[ok]][, .(gene, own_Rpv12_lfc = round(lfc, 2), own_Rpv12_padj = signif(padj, 3), own_Rpv12_DE = DE)], by = "gene", all.x = TRUE)
  p <- merge(p, ann_tab, by = "gene", all.x = TRUE)
  p[, `:=`(contrast = lab, in_26169 = gene %in% annot_pool,
           overlap_own = own_Rpv12_DE %in% TRUE, same_direction = own_Rpv12_DE %in% TRUE & sign(own_Rpv12_lfc) == sign(chit_path_lfc))]
  setcolorder(p, c("contrast", "gene", "symbol", "homolog_desc", "AGI", "identity_pct"))[order(-overlap_own, -abs(chit_path_lfc))]
}
L <- rbind(lst("p12", "m12", "o6", "Chitarrini inoc 12h vs mock 12h | own Rpv12 6 vs 0 hpi"),
           lst("p24", "m24", "o24", "Chitarrini inoc 24h vs mock 24h | own Rpv12 24 vs 0 hpi"))
fwrite(L, file.path(od, "pathogen_specific_genes_19_78.tsv"), sep = "\t")
cat(sprintf("overlap 12h: %d (same dir %d); overlap 24h: %d (same dir %d); not in 26,169: %d of 97\n",
            L[grepl("12h", contrast), sum(overlap_own)], L[grepl("12h", contrast), sum(same_direction)],
            L[grepl("24h", contrast), sum(overlap_own)], L[grepl("24h", contrast), sum(same_direction)], L[, sum(!in_26169)]))

## ---- 2. gene sets for enrichment -------------------------------------------------------
sets <- list(); add <- function(fam, set, dir, de, uni) sets[[length(sets) + 1]] <<- list(family = fam, set = set, dir = dir,
                                                                                          de = intersect(de, uni), uni = uni)
for (k in c("p12", "p24", "m12", "m24")) { U <- intersect(tested(chit[[k]]), annot_pool)
  for (d in c("all", "up", "down")) add("chit", c(p12 = "path_inoc12_v_mock12", p24 = "path_inoc24_v_mock24",
                                                 m12 = "mocktime_mock12_v_mock0", m24 = "mocktime_mock24_v_mock0")[[k]], d, deg(chit[[k]], d), U) }
pairs <- list(c("o6", "p12", "own6v0_x_path12"), c("o24", "p24", "own24v0_x_path24"), c("o6", "m12", "own6v0_x_mock12"), c("o24", "m24", "own24v0_x_mock24"))
for (pp in pairs) { o <- own[[pp[1]]]; c <- chit[[pp[2]]]; U <- Reduce(intersect, list(tested(o), tested(c), annot_pool))
  sh <- intersect(deg(o), deg(c)); m <- merge(o[gene %in% sh, .(gene, lo = lfc)], c[gene %in% sh, .(gene, lc = lfc)], by = "gene")
  add("own_x_chit", pp[3], "all", sh, U)
  add("own_x_chit", pp[3], "same_direction", m[sign(lo) == sign(lc), gene], U)
  add("own_x_chit", pp[3], "same_direction_up", m[lo > 0 & lc > 0, gene], U)
  add("own_x_chit", pp[3], "same_direction_down", m[lo < 0 & lc < 0, gene], U) }
setsum <- rbindlist(lapply(sets, function(s) data.table(family = s$family, set = s$set, direction = s$dir, n_set = length(s$de), n_universe = length(s$uni))))
print(setsum, nrows = 100)

## ---- topGO (settings of 08_GO_enrichment/scripts/02_topGO_enrichment.R) -------------------------
annd <- "08_GO_enrichment/results/annotations"; node_size <- 10L; min_set <- 10L; fdr_cut <- 0.05; w_cut <- 0.01
sources <- c("TAIR_GAF", "STRING_Athal", "STRING_Vitis")
g2go <- lapply(setNames(sources, sources), function(s) { x <- fread(file.path(annd, sprintf("gene2GO_BP_%s.tsv", s)))
  lapply(split(x$GO.ID, x$gene), unique) })
nm <- setNames(ifelse(ids$Athal.common.NAme %in% c("", NA, "-"), ids$PN40024_genotype_ENSMBL_ID,
                      paste0(ids$PN40024_genotype_ENSMBL_ID, "(", ids$Athal.common.NAme, ")")), ids$PN40024_genotype_ENSMBL_ID)
run_go <- function(src, s) {
  ann <- g2go[[src]]; U <- intersect(s$uni, names(ann)); de <- intersect(s$de, U)
  base <- data.table(source = src, family = s$family, set = s$set, direction = s$dir, n_set = length(s$de),
                     n_set_annotated = length(de), n_universe_annotated = length(U))
  if (length(de) < min_set) return(list(summary = base[, `:=`(n_FDR05 = NA_integer_, n_w01 = NA_integer_, skipped = TRUE)], sig = NULL))
  gl <- factor(as.integer(U %in% de), levels = 0:1); names(gl) <- U
  tg <- suppressMessages(new("topGOdata", ontology = "BP", allGenes = gl, annot = annFUN.gene2GO, gene2GO = ann[U], nodeSize = node_size))
  rw <- suppressMessages(runTest(tg, algorithm = "weight01", statistic = "fisher"))
  rc <- suppressMessages(runTest(tg, algorithm = "classic", statistic = "fisher"))
  pc <- score(rc); pw <- score(rw)[names(pc)]
  tab <- data.table(GO.ID = names(pc), classic = pc, weight01 = pw, classic_FDR = p.adjust(pc, "BH")); ts <- termStat(tg, tab$GO.ID)
  tab[, `:=`(Term = Term(GO.ID), n_annotated = ts$Annotated, n_DE = ts$Significant, n_expected = round(ts$Expected, 2),
             fold = round(ts$Significant / ts$Expected, 2))]
  sig <- tab[(classic_FDR < fdr_cut | weight01 < w_cut) & n_DE > n_expected][order(classic)]
  if (nrow(sig)) { gt <- genesInTerm(tg, sig$GO.ID)
    sig[, DE_genes := vapply(GO.ID, function(t) paste(nm[sort(intersect(gt[[t]], de))], collapse = ";"), "")] }
  list(summary = base[, `:=`(n_FDR05 = tab[, sum(classic_FDR < fdr_cut & n_DE > n_expected)],
                             n_w01 = tab[, sum(weight01 < w_cut & n_DE > n_expected)], skipped = FALSE)],
       sig = if (nrow(sig)) cbind(base, sig) else NULL)
}
jobs <- CJ(src = sources, i = seq_along(sets))
res <- mclapply(seq_len(nrow(jobs)), function(j) run_go(jobs$src[j], sets[[jobs$i[j]]]), mc.cores = 6L, mc.preschedule = FALSE)
stopifnot(!any(vapply(res, inherits, TRUE, "try-error")))
go_sum <- rbindlist(lapply(res, `[[`, "summary")); go_sig <- rbindlist(lapply(res, `[[`, "sig"), fill = TRUE)
fwrite(go_sum, file.path(od, "topGO_run_summary.csv")); fwrite(go_sig, file.path(od, "topGO_BP_significant.tsv"), sep = "\t")

## ---- STRING API (settings of 08_GO_enrichment/scripts/04_STRING_API_enrichment.R) ---------------
v2s <- fread("08_GO_enrichment/results/STRING_API/gene_to_STRING_protein.tsv"); g2s <- setNames(v2s$string_id, v2s$gene)
api <- "https://version-12-0.string-db.org/api/json/enrichment"; caller <- "plant_immunity_Vitis_GO_enrichment"
call_api <- function(ids, bg, tries = 4) { for (k in seq_len(tries)) {
    r <- try(POST(api, body = list(identifiers = paste(ids, collapse = "%0d"), background_string_identifiers = paste(bg, collapse = "%0d"),
                                   species = "29760", caller_identity = caller), encode = "form", timeout(600)), silent = TRUE)
    if (!inherits(r, "try-error") && status_code(r) == 200) return(content(r, "text", encoding = "UTF-8")); Sys.sleep(10 * k) }
  stop("STRING API failed") }
st_out <- list(); st_sum <- list()
for (s in sets) { tag <- sprintf("%s__%s__%s", s$family, s$set, s$dir)
  pid <- unique(na.omit(g2s[s$de])); bg <- unique(na.omit(g2s[s$uni]))
  if (length(pid) < 2) { st_sum[[tag]] <- data.table(family = s$family, set = s$set, direction = s$dir, n_proteins = length(pid), n_terms_FDR05 = NA_integer_); next }
  rf <- file.path(od, "STRING_raw", paste0(tag, ".json"))
  if (!file.exists(rf)) { writeLines(call_api(pid, bg), rf); Sys.sleep(1.5) }
  x <- fromJSON(readLines(rf, warn = FALSE)); n <- NROW(x)
  if (n) { x <- as.data.table(x); x[, inputGenes := vapply(inputGenes, paste, "", collapse = ";")]
    x[, preferredNames := vapply(preferredNames, paste, "", collapse = ";")]
    st_out[[tag]] <- cbind(data.table(family = s$family, set = s$set, direction = s$dir, n_proteins = length(pid), n_background = length(bg)), x) }
  st_sum[[tag]] <- data.table(family = s$family, set = s$set, direction = s$dir, n_proteins = length(pid), n_terms_FDR05 = n) }
st_res <- rbindlist(st_out, fill = TRUE); fwrite(st_res, file.path(od, "STRING_enrichment.tsv"), sep = "\t")
fwrite(rbindlist(st_sum), file.path(od, "STRING_run_summary.csv"))

## ---- KEGG (settings of 08_GO_enrichment/scripts/05_KEGG_enrichment.R; gene level) -----------------
kd <- "08_GO_enrichment/results/KEGG"
kv <- fread(file.path(kd, "kegg_snapshot_vvi.tsv"), colClasses = list(character = c("kegg_gene", "pathway")))
ka <- fread(file.path(kd, "kegg_snapshot_ath.tsv"), colClasses = list(character = c("kegg_gene", "pathway")))
conv <- fread("06_PCNWA/string-db/results/26169genes_conversions_gene_protein_IDs.tsv")
al <- setnames(fread(cmd = "zcat 06_PCNWA/string-db/raw_data/29760.protein.aliases.v12.0.txt.gz", sep = "\t", quote = "", header = FALSE, skip = 1),
               c("sid", "alias", "source"))
v2sk <- unique(merge(conv[Uniprot_proteinID != "", .(gene = ENSMBL_geneID, up = Uniprot_proteinID)],
                     unique(al[source %in% c("UniProt_AC", "Uniprot"), .(sid, up = alias)]), by = "up"))
g2k_v <- unique(merge(v2sk[, .(gene, sid)], unique(al[source == "KEGG_GENEID", .(sid, kegg_gene = alias)]), by = "sid")[, .(gene, kegg_gene)])
g2k_a <- ids[grepl("^AT[1-5CM]G[0-9]{5}$", toupper(locus_tag)), .(gene = PN40024_genotype_ENSMBL_ID, kegg_gene = toupper(locus_tag))]
routes <- list(vvi = list(map = g2k_v, kegg = kv), ath = list(map = g2k_a, kegg = ka))
run_kegg <- function(rt, s) { R <- routes[[rt]]
  t2g <- unique(merge(R$map, R$kegg[, .(kegg_gene, pathway)], by = "kegg_gene", allow.cartesian = TRUE)[, .(pathway, id = gene)])
  U <- intersect(intersect(s$uni, R$map$gene), t2g$id); D <- intersect(s$de, U)
  base <- data.table(route = rt, family = s$family, set = s$set, direction = s$dir, n_query = length(D), n_universe = length(U))
  if (length(D) < 10) return(list(sum = base[, n_FDR05 := NA_integer_], tab = NULL))
  e <- enricher(D, universe = U, TERM2GENE = as.data.frame(t2g), pvalueCutoff = 1, qvalueCutoff = 1, pAdjustMethod = "BH", minGSSize = 10, maxGSSize = 500)
  tab <- if (is.null(e)) data.table() else as.data.table(e@result)
  if (nrow(tab)) { tab <- merge(tab, unique(R$kegg[, .(ID = pathway, pathway_name = name)]), by = "ID", all.x = TRUE)
    num <- as.integer(sub("^[a-z]+", "", tab$ID)); tab[, overview_map := num >= 1100 & num < 1300]
    tab[, fold := round((Count / length(D)) / (as.numeric(sub("/.*", "", BgRatio)) / length(U)), 2)]; setorder(tab, pvalue) }
  list(sum = base[, n_FDR05 := if (nrow(tab)) tab[, sum(p.adjust < 0.05)] else 0L],
       tab = if (nrow(tab)) cbind(base, tab[, .(ID, pathway_name, overview_map, GeneRatio, BgRatio, Count, fold, pvalue, p.adjust, geneID)]) else NULL) }
kj <- CJ(rt = names(routes), i = seq_along(sets)); kres <- lapply(seq_len(nrow(kj)), function(j) run_kegg(kj$rt[j], sets[[kj$i[j]]]))
fwrite(rbindlist(lapply(kres, `[[`, "tab"), fill = TRUE), file.path(od, "KEGG_enrichment.tsv"), sep = "\t")
fwrite(rbindlist(lapply(kres, `[[`, "sum")), file.path(od, "KEGG_run_summary.csv"))

## ---- 3. marker panels --------------------------------------------------------------------------------
mk <- list(
  clock = c(CCA1 = "AT2G46830", LHY = "AT1G01060", RVE1 = "AT5G17300", RVE2 = "AT5G37260", RVE4 = "AT5G02840", RVE6 = "AT5G52660", RVE8 = "AT3G09600",
            PRR9 = "AT2G46790", PRR7 = "AT5G02810", PRR5 = "AT5G24470", PRR3 = "AT5G60100", TOC1 = "AT5G61380", GI = "AT1G22770", ELF4 = "AT2G40080",
            ELF3 = "AT2G25930", LUX = "AT3G46640", LNK1 = "AT5G64170", LNK2 = "AT3G54500", CDF1 = "AT5G62430", FKF1 = "AT1G68050", ZTL = "AT5G57360",
            CHE = "AT5G08330", BOA = "AT5G59570"),
  wound_JA = c(LOX2 = "AT3G45140", LOX3 = "AT1G17420", LOX4 = "AT1G72520", AOS = "AT5G42650", AOC1 = "AT3G25760", AOC2 = "AT3G25770", AOC3 = "AT3G25780",
               AOC4 = "AT1G13280", OPR3 = "AT2G06050", OPCL1 = "AT1G20510", JAR1 = "AT2G46370", JAZ1 = "AT1G19180", JAZ2 = "AT1G74950", JAZ3 = "AT3G17860",
               JAZ5 = "AT1G17380", JAZ6 = "AT1G72450", JAZ7 = "AT2G34600", JAZ8 = "AT1G30135", JAZ9 = "AT1G70700", JAZ10 = "AT5G13220", JAZ12 = "AT5G20900",
               MYC2 = "AT1G32640", VSP2 = "AT5G24770", JMT = "AT1G19640", ILL6 = "AT1G44350", CYP94B3 = "AT3G48520", CYP94C1 = "AT2G27690", ST2A = "AT5G07010"),
  touch_rapid_stress = c(ZAT10 = "AT1G27730", ZAT12 = "AT5G59820", WRKY40 = "AT1G80840", RAP2.6 = "AT1G43160", ERF104 = "AT5G61600", ERF105 = "AT5G51190",
                         TCH2_CML24 = "AT5G37770", TCH3_CML12 = "AT2G41100", TCH4_XTH22 = "AT5G57560", CML38 = "AT1G76650"),
  DAMP_related = c(PEPR1 = "AT1G73080", PEPR2 = "AT1G17750", PROPEP1 = "AT5G64900", PROPEP2 = "AT5G64890", PROPEP3 = "AT5G64905", DORN1 = "AT5G60300",
                   WAK1 = "AT1G21250", WAK2 = "AT1G21270", THE1 = "AT5G54380", FER = "AT3G51550"),
  starvation_dark = c(DIN6_ASN1 = "AT3G47340", DIN10 = "AT5G20250", DIN1_SEN1 = "AT4G35770", DIN2 = "AT3G60140", DIN11 = "AT3G49620", BCAT2 = "AT1G10070",
                      bZIP1 = "AT5G49450", bZIP53 = "AT3G62420", bZIP11 = "AT4G34590", DRM1 = "AT1G28330", TPS8 = "AT1G70290"),
  senescence = c(SAG12 = "AT5G45890", SAG13 = "AT2G29350", NAP = "AT1G69490", ORE1 = "AT5G39610", WRKY53 = "AT4G23810", SGR1 = "AT4G22920",
                 NYC1 = "AT4G13250", PAO = "AT3G44880"),
  hypoxia_water = c(ADH1 = "AT1G77120", PDC1 = "AT4G33070", PDC2 = "AT5G54960", SUS4 = "AT3G43190", SUS1 = "AT5G20830", HRE1 = "AT1G72360",
                    HRE2 = "AT2G47520", LBD41 = "AT3G02550", PCO1 = "AT5G15120", PCO2 = "AT5G39890", HB1 = "AT2G16060", AlaAT1 = "AT1G17290"),
  basal_defence = c(PR1 = "AT2G14610", PR2 = "AT3G57260", PR5 = "AT1G75040", PAL1 = "AT2G37040", PAL2 = "AT3G53260", FLS2 = "AT5G46330", CERK1 = "AT3G21630",
                    LYK5 = "AT2G33580", BAK1 = "AT4G33430", SOBIR1 = "AT2G31880", BIK1 = "AT2G39660", RBOHD = "AT5G47910", EDS1 = "AT3G48090",
                    PAD4 = "AT3G52430", SAG101 = "AT5G14930", SARD1 = "AT1G73805", CBP60g = "AT5G26920", ICS1 = "AT1G74710", PBS3 = "AT5G13320",
                    FMO1 = "AT1G19250", ALD1 = "AT2G13810", WRKY33 = "AT2G38470", WRKY70 = "AT3G56400", FRK1 = "AT2G19190", CYP81F2 = "AT5G57220",
                    MYB51 = "AT1G18570", NHL10 = "AT2G35980", PDF1.2 = "AT5G44420"),
  CHS_STS = c(TT4_CHS = "AT5G13930"))
mtab <- rbindlist(lapply(names(mk), function(g) data.table(panel = g, marker = names(mk[[g]]), AGI = unname(mk[[g]]))))
mm <- merge(mtab, ann_tab, by = "AGI", allow.cartesian = TRUE)                 # Vitis genes whose closest homolog is the marker
get <- function(x, p) { y <- x[, .(gene, l = round(lfc, 2), d = DE)]; setnames(y, c("l", "d"), paste0(p, c("_lfc", "_DE"))); y }
for (p in list(list(chit$m12, "chit_mock12v0"), list(chit$m24, "chit_mock24v0"), list(chit$p12, "chit_inoc12v12"), list(chit$p24, "chit_inoc24v24"),
               list(own$o6, "own_Rpv12_6v0"), list(own$o24, "own_Rpv12_24v0"))) mm <- merge(mm, get(p[[1]], p[[2]]), by = "gene", all.x = TRUE)
setorder(mm, panel, marker, gene)
fwrite(mm, file.path(od, "marker_genes_per_gene.tsv"), sep = "\t")
cat("markers without a Vitis gene (closest-homolog map):", paste(setdiff(mtab$marker, mm$marker), collapse = ", "), "\n")
cs <- c("chit_mock12v0", "chit_mock24v0", "chit_inoc12v12", "chit_inoc24v24", "own_Rpv12_6v0", "own_Rpv12_24v0")
msum <- rbindlist(lapply(split(mm, mm$panel), function(x) rbindlist(lapply(cs, function(c) { l <- x[[paste0(c, "_lfc")]]; d <- x[[paste0(c, "_DE")]] %in% TRUE
  data.table(panel = x$panel[1], contrast = c, n_genes = sum(!is.na(l)), DE_up = sum(d & l > 0, na.rm = TRUE), DE_down = sum(d & l < 0, na.rm = TRUE),
             median_lfc = round(median(l, na.rm = TRUE), 2), pct_lfc_pos = round(100 * mean(l > 0, na.rm = TRUE))) }))))
fwrite(msum, file.path(od, "marker_panel_summary.csv"))
conc <- rbindlist(lapply(split(mm, mm$panel), function(x) rbindlist(lapply(list(c("own_Rpv12_6v0", "chit_mock12v0"), c("own_Rpv12_24v0", "chit_mock24v0")),
  function(pq) { a <- x[[paste0(pq[1], "_lfc")]]; b <- x[[paste0(pq[2], "_lfc")]]; ok <- !is.na(a) & !is.na(b) & (abs(a) > 0.5 | abs(b) > 0.5)
    data.table(panel = x$panel[1], own = pq[1], chit = pq[2], n_genes_moving = sum(ok), same_sign = sum(sign(a[ok]) == sign(b[ok])),
               spearman_all = if (sum(!is.na(a) & !is.na(b)) > 4) round(cor(a, b, method = "spearman", use = "complete.obs"), 2) else NA_real_) }))))
fwrite(conc, file.path(od, "marker_panel_direction_own_vs_chit_mock.csv"))
print(dcast(msum, panel ~ contrast, value.var = "median_lfc")); print(conc)
writeLines(capture.output(sessionInfo()), file.path(od, "sessionInfo.txt"))
