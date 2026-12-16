# Companion Shiny app — *Playing with immunity*

Source code of the interactive companion to the manuscript, deployed at
<https://vierakovacova.shinyapps.io/playing_with_immunity/>. The app puts the
per-gene results of this repository behind one searchable interface: identifiers
and sequences, differential expression, expression profiles, genome-wide
expression distance and PCA, co-transcriptional modules, the AlphaFold2-Multimer
screen and the external Chitarrini et al. comparison.

## The two files

| File | What it does |
|---|---|
| `app.R` | The whole application: UI and server in one file. Opens `vitis_data.duckdb` read-only at startup, loads the small summary tables into memory, and queries the large ones (`deseq2_results`, `rlog_protected`, `raw_counts`, `af2_pair_models`) per gene. |
| `build_module_network.R` | One function, `build_module_network_png()`. For a focal gene it reads that gene's co-transcriptional partners from `CotranscModules/<gene>_info.csv`, keeps the 20 strongest by \|Pearson r\|, and draws a star network (igraph, Fruchterman-Reingold layout, seed 42) to `www/networks/<gene>_network.png`. The file is cached: it is drawn on first request and reused afterwards. |

### What the app shows

- **Home** — three cards: Gene search, Global view, About.
- **Gene search**, per gene: *Overview & IDs* (Ensembl PN40024.v4, UniProt,
  Phytozome, T2T GenBank, NCBI, TAIR10 crosswalk, genomic position, closest
  *Arabidopsis thaliana* homolog, CDS and protein FASTA download) · *Differential
  expression* (DESeq2 results with the batch-design check) · *Expression
  profiles* (rlog values under both ComBat tracks) · *Expression distance & PCA*
  (sample scores, PC1–PC4 loadings) · *Co-transcriptional module* (partner table
  and the network figure) · *AlphaFold2 structural tests* (pair-level and
  per-model ipTM/pTM/PAE) · *External validation — Chitarrini 2020*.
- **Global view** — genome-wide expression distance for this study and the three
  reprocessed external datasets, the comparison against the naive rlog + t-test
  track, the batch diagnostics, and the abbreviations.
- **About** — project information, bulk downloads (metadata, both rlog tracks,
  raw counts, DESeq2 and naive results) and the data and code links.

## What is not in this repository

The app needs data files that are too large for a code repository, and are
deposited elsewhere or produced by the analysis folders here:

| Needed at runtime | Size | Where it comes from |
|---|---|---|
| `vitis_data.duckdb` | 113 MB | built from the result tables of this repository and the deposited matrices (Zenodo 10.5281/zenodo.21623285) |
| `CotranscModules/<gene>_info.csv` (3,554 files) | 55 MB | `06_PCNWA/` module output |
| `www/` (per-gene module PCA SVGs, logos, cached network PNGs) | 172 MB | `06_PCNWA/` figures and institutional logos |
| `Vitis_vinifera.PN40024.v4.cds.all.fa`, `*.pep.all.fa` | 75 MB | Ensembl Plants PN40024.v4 |

The database holds 30 tables, 28 of which the app reads (`sizefactor_protected`
and `sizefactor_unprotected` are stored but not used): `metadata`, `module_info`, `deseq2_results`,
`historical_results`, `raw_counts`, `rlog_protected`, `rlog_unprotected`,
`pca_sample_scores`,
`pca_gene_loadings`, `aed_summary_all_studies`, `aed_top_contributors`,
`aed_gene_concentration_own`, `aed_gene_concentration_extended`,
`froussios_aed_summary`, `chitarrini_deseq2`, `af2_pairs`, `af2_pair_models`,
`historical_vs_deseq2_concordance`, `historical_vs_deseq2_overlap_summary`,
`method_leftail_enrichment`, `batch_design_audit`, `batch_sensitivity_by_contrast`,
`batch_pca_diagnostic_unadjusted`, `batch_pca_diagnostic_residual`,
`batch_gene_wise_wald`, `batch_gene_wise_lrt`, `batch_gene_wise_test_summary`,
`batch_by_condition_interaction_summary`.

## Dependencies and running

R packages: `shiny`, `shinythemes`, `shinyjs`, `shinyWidgets`, `shinycssloaders`,
`DT`, `dplyr`, `data.table`, `ggplot2`, `writexl`, `Biostrings` (Bioconductor),
`duckdb`, `igraph`.

With the data files in the same folder:

```r
shiny::runApp(".")
```

Deployment (shinyapps.io):

```r
rsconnect::deployApp(appDir = ".", appName = "playing_with_immunity",
                     appPrimaryDoc = "app.R")
```

The app must not call `setwd()`: the deployment container has no such path and
the application exits at startup if it tries.

## Figures and numbers

Values shown in the app follow the manuscript: differential expression is a
selection rule (FDR < 0.05 and |log2FC| > 1), modules require positive
correlation at r >= 0.8077 (the 99.5th percentile of all pairwise correlations)
with at least three partners, and the genome-wide expression distance is
reported descriptively, without significance tests.
