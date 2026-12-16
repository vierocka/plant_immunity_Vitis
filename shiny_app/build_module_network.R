# Co-transcriptional module network figure builder.
#
# For a focal gene: takes its top-20 co-transcriptional partners (by |Pearson
# correlation|, from CotranscModules/<gene>_info.csv) and draws a star network
# (focal gene in the center, partners around it, edges = correlation).
#
# Output: a cached PNG at www/networks/<gene_id>_network.png. Only regenerated
# if missing (call site is a lazy, on-click generation from the Shiny app).

suppressPackageStartupMessages({
  library(igraph)
})

# Builds (and caches) the network PNG for one gene. Returns the file path, or
# NULL if no module partners exist for this gene.
build_module_network_png <- function(gene_id, metadata, out_dir = "www/networks", top_n = 20, force = FALSE) {
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  out_path <- file.path(out_dir, paste0(gene_id, "_network.png"))
  if (file.exists(out_path) && !force) return(out_path)

  cotr_path <- file.path("CotranscModules", paste0(gene_id, "_info.csv"))
  if (!file.exists(cotr_path)) return(NULL)
  CotrPart <- read.table(cotr_path, sep = "\t", header = TRUE)
  CotrPart <- CotrPart[order(-abs(CotrPart[, 1])), , drop = FALSE]
  partners <- head(rownames(CotrPart), top_n)
  partner_corr <- head(CotrPart[, 1], top_n)
  if (length(partners) == 0) return(NULL)

  common_name <- function(id) {
    n <- metadata$Athal.common.NAme[match(id, metadata$PN40024_genotype_ENSMBL_ID)]
    if (is.na(n) || n == "") id else n
  }
  all_ids <- c(gene_id, partners)
  all_labels <- vapply(all_ids, common_name, character(1))

  edges <- data.frame(from = gene_id, to = partners, r = partner_corr)
  g <- graph_from_data_frame(edges, directed = FALSE, vertices = data.frame(name = all_ids, label = all_labels))
  V(g)$is_focal <- V(g)$name == gene_id

  png(out_path, width = 1000, height = 1000, res = 150)
  on.exit(dev.off(), add = TRUE)
  set.seed(42)
  layout <- layout_with_fr(g)
  plot(g, layout = layout,
       vertex.label = V(g)$label,
       vertex.size = ifelse(V(g)$is_focal, 22, 14),
       vertex.color = ifelse(V(g)$is_focal, "goldenrod", "cornflowerblue"),
       vertex.label.cex = 0.85, vertex.label.color = "black",
       edge.color = "grey65", edge.width = 1,
       main = sprintf("%s — top %d co-transcriptional partners", gene_id, length(partners)))
  legend("bottomleft", legend = "Co-transcriptional edge (Pearson r)", col = "grey65", lty = 1, bty = "n", cex = 0.75)

  out_path
}
