library(shiny)
library(shinythemes)
library(dplyr)
library(DT)
library(ggplot2)
library(shinyjs)
library(shinyWidgets)
library(data.table)
library(shinycssloaders)
library(writexl)
library(Biostrings)
library(duckdb)

source("build_module_network.R")

# ---------------------------------------------------------------------------
# One-time startup
# ---------------------------------------------------------------------------
con <- dbConnect(duckdb(), "vitis_data.duckdb", read_only = TRUE)

metadata                               <- dbReadTable(con, "metadata")
module_info                            <- dbReadTable(con, "module_info")
af2_pairs                              <- dbReadTable(con, "af2_pairs")
aed_top_contributors                   <- dbReadTable(con, "aed_top_contributors")
aed_summary_all_studies                <- dbReadTable(con, "aed_summary_all_studies")
aed_gene_concentration_own             <- dbReadTable(con, "aed_gene_concentration_own")
aed_gene_concentration_extended        <- dbReadTable(con, "aed_gene_concentration_extended")
historical_vs_deseq2_concordance       <- dbReadTable(con, "historical_vs_deseq2_concordance")
historical_vs_deseq2_overlap_summary   <- dbReadTable(con, "historical_vs_deseq2_overlap_summary")
method_leftail_enrichment              <- dbReadTable(con, "method_leftail_enrichment")
batch_sensitivity_by_contrast          <- dbReadTable(con, "batch_sensitivity_by_contrast")
batch_design_audit                     <- dbReadTable(con, "batch_design_audit")
batch_pca_diagnostic_unadjusted        <- dbReadTable(con, "batch_pca_diagnostic_unadjusted")
batch_pca_diagnostic_residual          <- dbReadTable(con, "batch_pca_diagnostic_residual")
batch_gene_wise_test_summary           <- dbReadTable(con, "batch_gene_wise_test_summary")
batch_by_condition_interaction_summary <- dbReadTable(con, "batch_by_condition_interaction_summary")
froussios_aed_summary                  <- dbReadTable(con, "froussios_aed_summary")
pca_sample_scores                      <- dbReadTable(con, "pca_sample_scores")
pca_scores_protected                   <- pca_sample_scores[pca_sample_scores$method == "protected", ]
# timepoint round-trips through CSV as integer (fread type inference), but
# TIME_SHAPE_MAP below is keyed by character "0"/"6"/"24" -- force back to
# character/factor or ggplot treats it as continuous ("Continuous value
# supplied to a discrete scale").
pca_scores_protected$timepoint <- factor(as.character(pca_scores_protected$timepoint), levels = c("0", "6", "24"))

# "OwnStudy" -> "Hadlik2026" for display only; underlying data/files unchanged.
relabel_study <- function(x) ifelse(x == "OwnStudy", "Hadlik2026", x)

# The source CSVs call the rlog+unprotected-ComBat+Welch-t-test sensitivity
# track "historical" in both prose and column names; the app calls it "naive"
# throughout. Renames column names for display only -- underlying data/files
# unchanged.
rename_historical_cols <- function(df) {
  m <- c(n_historical = "n_naive", fraction_historical_recovered = "fraction_naive_recovered",
         historical = "naive", overlap_pct_historical = "overlap_pct_naive",
         strict_pct_historical = "strict_pct_naive", n_left_tail_also_historical_DE = "n_left_tail_also_naive_DE",
         pct_left_tail_also_historical_DE = "pct_left_tail_also_naive_DE")
  names(df) <- ifelse(names(df) %in% names(m), m[names(df)], names(df))
  df
}
aed_summary_all_studies$dataset <- relabel_study(aed_summary_all_studies$dataset)
if ("dataset" %in% names(aed_gene_concentration_extended)) {
  aed_gene_concentration_extended$dataset <- relabel_study(aed_gene_concentration_extended$dataset)
}

TIME_LEVELS <- c("0", "6", "24")
order_by_geno_time <- function(df, time_col = "timing") {
  df[[time_col]] <- factor(as.character(df[[time_col]]), levels = TIME_LEVELS)
  df[order(df$genotype, df[[time_col]]), ]
}

SAMPLE_GROUPS <- c("Rpv12.0", "Rpv12.6", "Rpv12.24",
                    "Rpv12.1.0", "Rpv12.1.6", "Rpv12.1.24",
                    "Rpv12.1.3.0", "Rpv12.1.3.6", "Rpv12.1.3.24",
                    "Susceptible.0", "Susceptible.6", "Susceptible.24")
SAMPLE_REPS <- c("A", "B", "C")
SAMPLE_COLS <- as.vector(outer(SAMPLE_GROUPS, SAMPLE_REPS, paste, sep = "."))
GROUP_LABELS <- c("Rpv12_0hpi", "Rpv12_6hpi", "Rpv12_24hpi",
                   "Rpv12+1_0hpi", "Rpv12+1_6hpi", "Rpv12+1_24hpi",
                   "Rpv12+1+3_0hpi", "Rpv12+1+3_6hpi", "Rpv12+1+3_24hpi",
                   "susceptible_0hpi", "susceptible_6hpi", "susceptible_24hpi")
GENO_COLORS <- c(rep("goldenrod", 3), rep("salmon", 3), rep("cornflowerblue", 3), rep("dimgray", 3))
GENO_COLOR_MAP <- c("Susceptible" = "dimgray", "Rpv12" = "goldenrod", "Rpv12+1" = "salmon", "Rpv12+1+3" = "cornflowerblue")
TIME_SHAPE_MAP <- c("0" = 16, "6" = 17, "24" = 15)

gene_query <- function(table, col, gene_id) {
  dbGetQuery(con, sprintf("SELECT * FROM %s WHERE %s = ?", table, col), params = list(gene_id))
}

# ---- shared numeric/p-value formatting -------------------------------------
fmt_p <- function(x) {
  ifelse(is.na(x), NA_character_,
         ifelse(x < 0.001, formatC(x, format = "e", digits = 2), formatC(x, format = "f", digits = 4)))
}
round_df <- function(df, digits = 3, p_cols = character(0)) {
  for (col in names(df)) {
    if (col %in% p_cols) {
      df[[col]] <- fmt_p(df[[col]])
    } else if (is.numeric(df[[col]])) {
      df[[col]] <- round(df[[col]], digits)
    }
  }
  df
}
bottom_space <- tagList(tags$br(), tags$br(), tags$br())

# Small "i" icon with click-to-open popover -- used throughout Global view to
# keep section headers compact while still explaining what each table shows,
# instead of a permanently-visible paragraph.
info_icon <- function(html_content, title = "About this section") {
  tags$span(icon("circle-info"),
             style = "cursor:pointer; color:#2980b9; margin-left:6px; font-size:14px;",
             `data-toggle` = "popover", `data-html` = "true", `data-trigger` = "click",
             `data-placement` = "right", `data-container` = "body",
             title = title, `data-content` = as.character(html_content))
}

pca_scatter_plot <- function(pc_x, pc_y, title) {
  ggplot(pca_scores_protected, aes(.data[[pc_x]], .data[[pc_y]], color = genotype, shape = timepoint)) +
    geom_point(size = 3) +
    scale_color_manual(values = GENO_COLOR_MAP) +
    scale_shape_manual(values = TIME_SHAPE_MAP) +
    labs(title = title, x = pc_x, y = pc_y, color = "Genotype", shape = "Timepoint (hpi)") +
    theme_bw(base_size = 12)
}

# ---------------------------------------------------------------------------
# UI
# ---------------------------------------------------------------------------
ui <- fluidPage(
  theme = shinytheme("cerulean"),
  useShinyjs(),

  tags$head(
    tags$title("Grapevine Guardians"),
    tags$style(HTML("
      body { background-color: #f7fafc; padding-bottom: 50px; }
      .app-hero { text-align: center; padding: 30px 20px 20px 20px;
        background: linear-gradient(180deg, #eaf3fb 0%, #f7fafc 100%);
        border-bottom: 1px solid #dbe7f0; margin-bottom: 14px; }
      .app-hero h1 { color: #1a3a5c; font-family: 'Segoe UI', Tahoma, sans-serif; font-weight: 300;
        font-size: 2.1rem; margin-bottom: 6px; }
      .app-hero .tagline { color: #4a6b85; font-size: 14px; max-width: 720px; margin: 0 auto 14px auto; line-height: 1.4; }
      .home-cards { display: flex; justify-content: center; gap: 26px; flex-wrap: wrap; margin: 26px 0; }
      .home-card { width: 220px; padding: 26px 14px; text-align: center; background: white; border: 1px solid #dbe7f0;
        border-radius: 10px; box-shadow: 0 1px 4px rgba(0,0,0,0.05); cursor: pointer; transition: transform 0.15s ease, box-shadow 0.15s ease; }
      .home-card:hover { transform: translateY(-3px); box-shadow: 0 4px 10px rgba(0,0,0,0.08); }
      .home-card .fa, .home-card svg { color: #2980b9; margin-bottom: 10px; }
      .home-card h4 { color: #1a3a5c; margin: 6px 0 4px 0; }
      .home-card p { color: #6b8ba3; font-size: 12px; margin: 0; }
      .search-pill-wrap { display: flex; justify-content: center; gap: 10px; max-width: 640px; margin: 0 auto; }
      .search-pill-wrap .form-control { border-radius: 24px; padding: 10px 20px; border: 1px solid #b9d3e6;
        box-shadow: 0 1px 4px rgba(0,0,0,0.05); font-size: 15px; }
      .search-pill-wrap .btn-search { border-radius: 24px; background-color: #2980b9; color: white; border: none; padding: 10px 26px; }
      .example-chips { margin-top: 12px; font-size: 12px; color: #6b8ba3; }
      .example-chips a { margin: 0 6px; color: #2980b9; text-decoration: none; font-weight: 600; }
      .example-chips a:hover { text-decoration: underline; }
      .section-label { text-transform: uppercase; letter-spacing: 0.06em; font-size: 11px; color: #6b8ba3;
        font-weight: 700; margin: 14px 0 6px 0; }
      .info-panel { background: #f0f6ff; border: 1px solid #dbe7f0; border-radius: 6px; padding: 10px 16px; margin-bottom: 12px; font-size: 13px; }
      .batch-warning { color: #a15c00; font-size: 12px; }
      .nav-tabs>li>a { color: #2c5470; padding: 8px 12px; }
      .tab-content { padding-top: 6px; }
      table.dataTable { font-size: 13px; }
      .close-icon-btn { padding: 2px 8px; }
      #bottomNav { position: fixed; bottom: 0; left: 0; right: 0; background: white; border-top: 1px solid #dbe7f0;
        box-shadow: 0 -1px 6px rgba(0,0,0,0.06); padding: 8px 16px; z-index: 1000; text-align: center; }
      #bottomNav .btn { margin: 0 6px; background-color: #2E8B57; color: white; border: none; }
      #backToTop { position: fixed; bottom: 60px; right: 20px; z-index: 1000; display: none; }
    ")),
    tags$script(HTML("
      function initPopovers(){ $('[data-toggle=\"popover\"]').popover({html:true}); }
      $(document).ready(function(){
        $(window).scroll(function(){
          if ($(this).scrollTop() > 100) { $('#backToTop').fadeIn(); } else { $('#backToTop').fadeOut(); }
        });
        $('#backToTop').click(function(){ $('html, body').animate({scrollTop : 0}, 400); return false; });
        initPopovers();
        // re-init after any Shiny render, and close an open popover on outside click
        $(document).on('shiny:value shiny:visualchange', function(){ initPopovers(); });
        $('body').on('click', function (e) {
          $('[data-toggle=\"popover\"]').each(function () {
            if (!$(this).is(e.target) && $(this).has(e.target).length === 0 && $('.popover').has(e.target).length === 0) {
              $(this).popover('hide');
            }
          });
        });
      });
    "))
  ),

  tabsetPanel(id = "mainTabs",

    # ------------------------------------------------------------------ HOME
    tabPanel("Home", value = "homeTab", icon = icon("house"),
      div(class = "app-hero",
          h1("Grapevine Guardians"),
          div(class = "tagline",
              "A browser for the Rpv12 pyramiding grapevine immunity dataset — four genotypes ",
              "(susceptible control, Rpv12, Rpv12+1, Rpv12+1+3), sampled at 0/6/24 hours post-",
              tags$em("Plasmopara viticola"), " inoculation, three plants per genotype, one leaf per plant and time point.")),
      div(class = "home-cards",
          div(class = "home-card", onclick = "Shiny.setInputValue('goTo', 'searchTab', {priority: 'event'})",
              icon("magnifying-glass", class = "fa-3x"), h4("Gene search"), p("Look up a gene and see its full evidence trail")),
          div(class = "home-card", onclick = "Shiny.setInputValue('goTo', 'globalTab', {priority: 'event'})",
              icon("chart-line", class = "fa-3x"), h4("Global view"), p("Expression distance, method comparison, abbreviations")),
          div(class = "home-card", onclick = "Shiny.setInputValue('goTo', 'aboutTab', {priority: 'event'})",
              icon("circle-info", class = "fa-3x"), h4("About"), p("Project information, downloads, code"))
      ),
      bottom_space
    ),

    # ------------------------------------------------------------ GENE SEARCH
    tabPanel("Gene search", value = "searchTab", icon = icon("magnifying-glass"),
      tags$br(),
      div(class = "search-pill-wrap",
          textInput("searchQuery", NULL, placeholder = "Search by Vitis Ensembl ID, UniProt ID, or Arabidopsis gene symbol (e.g. SOBIR1)...", width = "100%"),
          actionButton("searchBtn", "Search", icon = icon("search"), class = "btn-search")
      ),
      div(class = "example-chips", "Try: ",
          actionLink("ex1", "LRIP1"), actionLink("ex2", "SOBIR1"),
          actionLink("ex3", "Vitvi01g04416"), actionLink("ex4", "WRKY48")),
      tags$br(),
      uiOutput("searchHint"),
      withSpinner(DTOutput("searchResults"), type = 6),
      tags$br(),

      conditionalPanel(condition = "output.geneSelectedFlag == 'yes'",
        hr(),
        uiOutput("geneHeaderText"),
        tabsetPanel(id = "geneSubTabs",
          tabPanel("Overview & IDs",
            tags$br(), tableOutput("rowDetails"),
            fluidRow(
              column(6, align = "right", downloadButton("downloadCDSseq", "Download CDS (nt, fasta)")),
              column(6, align = "left",  downloadButton("downloadProtseq", "Download Protein (aa, fasta)"))
            ),
            fluidRow(
              column(4, align = "right",  uiOutput("UniprotLink")),
              column(4, align = "center", uiOutput("Ncbiacc")),
              column(4, align = "left",   uiOutput("TAIR10protLink"))
            ),
            bottom_space
          ),
          tabPanel("Differential expression",
            tags$br(),
            div(class = "info-panel",
                "Primary calls: DESeq2 negative-binomial GLMs on raw counts (", tags$code("~ batch + condition"),
                "), apeglm-shrunken log2 fold changes, Benjamini-Hochberg adjustment. A gene is called differentially expressed when FDR < 0.05 and |log2FC| > 1; this pair of cut-offs is a selection rule, not a test of the fold-change threshold. See Global view > Method comparison for the naive-method cross-check."),
            fluidRow(
              column(6, tableOutput("deseq2Table")),
              column(6, plotOutput("deseq2Plot", height = "320px"))
            ),
            uiOutput("batchGeneNote"),
            tags$hr(),
            h5("Batch design by contrast — a fixed property of the experiment, the same for every gene"),
            "Compare this against the log2FC/DE calls above: a contrast whose resistant or susceptible cell sits entirely in one sequencing batch is more vulnerable to a batch/condition confound.",
            tableOutput("batchDesignTable"),
            bottom_space
          ),
          tabPanel("Expression profiles",
            tags$br(),
            div(class = "info-panel",
                "The \"protected\" track corrects for sequencing batch while explicitly protecting genotype×timepoint as a ",
                "covariate, so real biological differences are not partly absorbed into the batch correction — this is the ",
                "primary track used throughout the manuscript (batch–PC1 correlation ρ=−0.062, vs. ρ=−0.137 unprotected, vs. ",
                "ρ=−0.640 on uncorrected raw counts). The \"unprotected\" track is shown alongside it as a robustness check: ",
                "if this gene's pattern looks similar under both corrections, the result is unlikely to be a batch artifact; ",
                "if the two diverge sharply, batch structure may be contributing to the apparent signal, and the DESeq2 call ",
                "for this gene (built from raw counts with an explicit ", tags$code("~ batch + condition"), " term, not from ",
                "either rlog track) should be weighed more cautiously. The paired t-test below gives a per-gene, quantitative ",
                "version of that same comparison."),
            fluidRow(column(6, plotOutput("BoxPlotProtected")), column(6, plotOutput("BoxPlotUnprotected"))),
            div(class = "info-panel", uiOutput("proteinUnprotTtest")),
            bottom_space
          ),
          tabPanel("Expression distance & PCA",
            tags$br(),
            h4("Expression distance: this gene's share"),
            div(class = "info-panel",
                "Think of every gene as having its own small \"share\" of how different a resistant genotype looks from the ",
                "susceptible control. The genome-wide expression distance (AED in earlier versions of this app) adds that share up across ", tags$strong("every gene"),
                " in the genome, giving one number per comparison. A single gene's own share — its own squared change in ",
                "batch-corrected expression, sometimes written ED", tags$sub("i"), " — is what's shown below; genes with a ",
                "bigger share move the aggregate more. This framing follows ",
                tags$a(href = "https://www.cell.com/cell-reports/fulltext/S2211-1247(17)30999-3",
                       "Nourmohammad et al. (2017), Cell Reports 20(6):1385–1395", target = "_blank"),
                ", who quantify expression divergence the same way — gene by gene, then summed to characterize how far a ",
                "whole transcriptome has shifted. See the manuscript and Global view > Expression distance for the full method."),
            tableOutput("aedGeneTable"),
            tags$hr(),
            h4("PCA loading (PC1–6, both ComBat tracks)"),
            "Rank is this gene's contribution rank out of all 26,169 genes for that PC.",
            fluidRow(
              column(6, h5("Protected ComBat (primary)"), tableOutput("pcaProtectedTable")),
              column(6, h5("Unprotected ComBat (sensitivity)"), tableOutput("pcaUnprotectedTable"))
            ),
            div(class = "info-panel",
                tags$strong("What do PC1–4 separate, per the manuscript:"), tags$br(),
                "PC1 (40.3% of variance): the dominant gradient, with Rpv12+1+3 separating most from the susceptible control; its highest-contributing genes are enriched for proteins with a signal peptide (UniProt keyword 'Signal', FDR = 3.35e-07).", tags$br(),
                "PC2 (12.2%): separates Rpv12, Rpv12+1 and Rpv12+1+3 from the susceptible genotype; top genes enriched for domains typical of NLR immune receptors (InterPro APAF-1 helical domain, FDR = 6.95e-06; NB-ARC, FDR = 7.52e-06).", tags$br(),
                "PC3 (11.4%): separates Rpv12+1 from the other genotypes; top genes enriched for the UniProt keyword 'Hypersensitive response' (three genes, FDR = 0.031).", tags$br(),
                "PC4 (8.17%): top genes enriched for a mixed STRING local-network cluster that includes systemic-acquired-resistance annotations (three genes, FDR = 0.029)."),
            tags$hr(),
            h4("Overall sample clustering (protected ComBat track)"),
            fluidRow(
              column(6, plotOutput("pcaScatter12")),
              column(6, plotOutput("pcaScatter34"))
            ),
            bottom_space
          ),
          tabPanel("Co-transcriptional module",
            tags$br(),
            actionButton("showModuleBtn", "Show co-transcriptional module details", icon = icon("chevron-down")),
            uiOutput("moduleDetailArea"),
            bottom_space
          ),
          tabPanel("AlphaFold2 structural tests",
            tags$br(),
            uiOutput("af2Summary"),
            h5("Tested pairs — click a row for full per-model detail"),
            DTOutput("af2PairsTable"),
            uiOutput("af2ModelDetailArea"),
            bottom_space
          ),
          tabPanel("External validation — Chitarrini 2020",
            tags$br(),
            div(class = "info-panel",
                "Chitarrini et al. 2020 (ENA PRJEB28042) is an independent public Rpv12-carrying dataset, reprocessed through ",
                "this study's own pipeline (Additional file 13: Table S9; Additional file 14: Figure S7). Early-timepoint overlap tends to be directionally concordant; by 24 hpi the overlap ",
                "persists but direction agreement is weaker. The comparison is descriptive: the two studies differ in genotype, inoculation system and time points."),
            tableOutput("chitarriniTable"),
            bottom_space
          )
        )
      ),
      bottom_space
    ),

    # ------------------------------------------------------------- GLOBAL VIEW
    tabPanel("Global view", value = "globalTab", icon = icon("chart-line"),
      tags$br(),
      tabsetPanel(id = "globalSubTabs",
        tabPanel("Expression distance",
          tags$br(),
          h4("Genome-wide expression distance",
             info_icon(paste0(
               "The genome-wide expression distance is the mean squared difference in batch-corrected, size-factor-normalized ",
               "log2 expression across all 26,169 genes, between a resistant genotype and the susceptible reference at the ",
               "same time point, or between two time points of one genotype. It is reported <strong>without significance ",
               "tests</strong>: with three libraries per group and one genotype per locus combination, a p value would test ",
               "sampling noise, not the effect of the loci. Magnitudes are read against references instead — 1.21-2.21 between ",
               "a resistant genotype and the control, 0.84 between two sequencing experiments of one isogenic Arabidopsis line, ",
               "0.20-0.22 between replicate groups of the same genotype and time point. Gene concentration ranks genes by their ",
               "squared difference and reports the cumulative % of genes needed to reach 50/75/80/90/95% of the total: a low % ",
               "means the difference sits in a few genes, a high % that it is diffuse. Framing follows Nourmohammad et al. (2017), ",
               "Cell Reports 20(6):1385-1395."
             ), title = "What is the genome-wide expression distance?")),
          conditionalPanel(condition = "output.aedStudyPicked == 'no'",
            "Pick a study to see its expression distances.",
            div(class = "home-cards",
                div(class = "home-card", onclick = "Shiny.setInputValue('aedStudy', 'Hadlik2026', {priority: 'event'})",
                    icon("dna", class = "fa-2x"), h4("Hadlik2026"), p("This study — 4 genotypes, 9 contrasts")),
                div(class = "home-card", onclick = "Shiny.setInputValue('aedStudy', 'Chitarrini2020', {priority: 'event'})",
                    icon("dna", class = "fa-2x"), h4("Chitarrini2020"), p("Independent Rpv12 dataset")),
                div(class = "home-card", onclick = "Shiny.setInputValue('aedStudy', 'Shi2024', {priority: 'event'})",
                    icon("dna", class = "fa-2x"), h4("Shi2024"), p("RUN1/RPV1 microvine, 3 sub-projects")),
                div(class = "home-card", onclick = "Shiny.setInputValue('aedStudy', 'Froussios2019', {priority: 'event'})",
                    icon("flask", class = "fa-2x"), h4("Froussios2019"), p("Isogenic technical noise ceiling"))
            )
          ),
          conditionalPanel(condition = "output.aedStudyPicked == 'yes'",
            actionButton("aedBackToOverview", "← Back to the overview", icon = icon("arrow-left")),
            uiOutput("aedStudyDetailArea")
          ),
          bottom_space
        ),
        tabPanel("Method comparison",
          tags$br(),
          h4("DESeq2 vs. naive: overlap by contrast",
             info_icon(paste0(
               "Primary DE calls come from DESeq2 negative-binomial GLMs on raw counts (<code>~ batch + condition</code>). ",
               "As a conservative sensitivity check, a \"naive\" track reconstructs the earlier rlog + UNPROTECTED-ComBat ",
               "+ pooled Welch t-test pipeline. The tables below show, per contrast, how many genes each method calls DE, ",
               "how much they overlap (Jaccard), and what fraction of the naive calls DESeq2 recovers."
             ))),
          DTOutput("methodConcordanceTable"),
          DTOutput("methodOverlapSummaryTable"),
          tags$hr(),
          h4("Left-tail FDR enrichment",
             info_icon("For each contrast: are genes in DESeq2's most significant 1% tail (lowest FDR) enriched for agreement with the naive method, beyond chance? One-sided Fisher's exact test on a 2×2 table (in left tail vs. not) × (naive-DE vs. not).")),
          DTOutput("leftTailTable"),
          tags$hr(),
          h4("How much batch covariation remains?",
             info_icon(paste0(
               "<code>partial_R2_batch_given_condition</code> is how much of each principal component's variance batch explains ",
               "after accounting for genotype×time. Left: before any correction (VST, unadjusted) — batch signal is strong. ",
               "Right: after the DESeq2 model (negative-binomial Pearson residuals) — batch signal at the whole-model level is ",
               "essentially gone. The two tables below add a caveat and a per-contrast design check: many individual genes still ",
               "carry a significant batch coefficient, and some contrasts have a genotype×time group confined to a single sequencing batch."
             ))),
          fluidRow(
            column(6, h5("Before correction (VST, unadjusted)"), div(style = "overflow-x:auto;", tableOutput("batchPcaUnadjustedTable"))),
            column(6, h5("After the DESeq2 model (NB Pearson residuals)"), div(style = "overflow-x:auto;", tableOutput("batchPcaResidualTable")))
          ),
          fluidRow(
            column(6, h5("Genome-wide batch-term significance (per gene)"), tableOutput("batchGeneWiseSummaryTable")),
            column(6, h5("Design confound by contrast"), tableOutput("batchSensitivityTable"))
          ),
          bottom_space
        ),
        tabPanel("Abbreviations",
          tags$br(),
          tags$span("Color code:", style = "font-weight:bold; color:dimgray;"), tags$br(),
          tags$img(src = "legend.png", width = "600px"), tags$br(), tags$br(),
          tags$span("Rpv12 — goldenrod  |  Rpv12+1 — salmon  |  Rpv12+1+3 — cornflowerblue  |  susceptible control ('Pinot Noir') — dimgray",
                     style = "color:dimgray;"),
          tags$br(), tags$br(),
          tags$span("Timepoint symbols: circle = 0 hpi, triangle = 6 hpi, square = 24 hpi", style = "color:dimgray;"),
          tags$br(), tags$br(),
          tags$span("Measures used in the paper and in this app:", style = "font-weight:bold; color:dimgray;"), tags$br(),
          tags$span("Differential expression — DESeq2 with the design ~ batch + condition, apeglm-shrunken log2 fold changes, Benjamini-Hochberg adjustment; a gene is called differentially expressed when FDR < 0.05 and |log2FC| > 1, which is a selection rule, not a test of the fold-change threshold.", style = "color:dimgray;"), tags$br(),
          tags$span("Genome-wide expression distance (AED in earlier versions) — the mean squared difference in batch-corrected, size-factor-normalized log2 expression across all 26,169 genes between two groups of libraries; descriptive, reported without significance tests.", style = "color:dimgray;"), tags$br(),
          tags$span("Co-transcriptional module — a gene together with every gene positively correlated with it at Pearson r ≥ 0.8077 (rlog, condition-protected ComBat), provided at least three such partners exist.", style = "color:dimgray;"), tags$br(),
          tags$span("Temporal-response categories — IEV (0 hpi, or 0 and 6 hpi), ER (6 and 24 hpi), TSR (only 6 hpi), LR (only 24 hpi), SCh (all three time points), CP (every other pattern). They label patterns of DE calls and do not by themselves demonstrate a physiological response.", style = "color:dimgray;"), tags$br(),
          tags$span("Genotype-sharing groups — I: all three resistant genotypes; II: Rpv12 and Rpv12+1; III: Rpv12+1 and Rpv12+1+3; IV: Rpv12 and Rpv12+1+3; V: one genotype only (Va, Vb, Vc); VI: complex patterns across genotypes. Each call is made against the susceptible control, so the groups describe patterns of calls, not tested contrasts between genotypes.", style = "color:dimgray;"),
          tags$br(), tags$br(),
          tags$span("Sample IDs: A/B/C = plant, .0/.6/.24 = hours post inoculation — e.g. Rpv12+1.0.A = Rpv12+1, 0 hpi, plant A",
                     style = "color:dimgray;"),
          tags$br(), tags$br(),
          tags$a(href = "https://string-db.org/", ">> STRING-DB", style = "color:dimgray;", target = "_blank"), tags$br(),
          tags$a(href = "https://www.pantherdb.org/", ">> PANTHER-DB", style = "color:dimgray;", target = "_blank"),
          bottom_space
        )
      )
    ),

    # ------------------------------------------------------------------ ABOUT
    tabPanel("About", value = "aboutTab", icon = icon("circle-info"),
      tags$br(),
      tabsetPanel(id = "aboutSubTabs", selected = "Project information",
        tabPanel("Project information",
          tags$br(),
          div(style = "max-width: 820px;",
            "Downy mildew (", tags$em("Plasmopara viticola"), ") threatens grapevine production; pyramiding resistance loci ",
            "(Rpv genes) is a central breeding strategy for durable field resistance, but how stacked loci affect early ",
            "immune signaling is poorly understood. This study profiled four grapevine genotypes — carrying single (Rpv12), ",
            "double (Rpv12+1), or triple (Rpv12+1+3) resistance loci, plus a susceptible control ('Pinot Noir') — inoculated ",
            "with ", tags$em("P. viticola"), ". Three plants per genotype were inoculated on three leaves each; one leaf per plant was ",
            "collected at 0 (at inoculation), 6 and 24 hours post-inoculation (hpi), giving 36 RNA-seq libraries and 26,169 ",
            "protein-coding genes retained after the 15-read filter. The analysis combines differential expression, the ",
            "genome-wide expression distance and co-transcriptional networks with an AlphaFold2-Multimer screen that proposes ",
            "candidate protein interactions; those are predictions and were not tested experimentally. Each locus combination ",
            "is represented by one breeding genotype, so comparisons between genotypes are descriptive: the effect of the loci ",
            "cannot be separated from the genetic background."
          ),
          tags$br(), tags$h4("Acknowledgement"),
          fluidRow(column(width = 12, align = "left", div(
            div(style = "display: inline-block; width: 150px;", tags$img(src = "Vinselekt_Michlovsky.png", height = "75px")),
            div(style = "display: inline-block; width: 150px;", tags$img(src = "Mendelu_logo_2019.jpg", height = "75px")),
            div(style = "display: inline-block; width: 150px;", tags$img(src = "UoC.png", height = "75px"))
          ))),
          tags$br(), span("Contact:", style = "font-weight:bold; color:dimgray;"), tags$br(),
          tags$a(href = "https://www.linkedin.com/in/viera-kovacova-35927877/", ">> Viera Kovacova, PhD", style = "color:dimgray;", target = "_blank"), tags$br(),
          tags$a(href = "https://is.mendelu.cz/lide/clovek.pl?id=3560", ">> Prof. Miroslav Baranek, PhD", style = "color:dimgray;", target = "_blank"),
          bottom_space
        ),
        tabPanel("Bulk downloads",
          tags$br(),
          tags$span("Data overview table (26,169 detected transcripts):", style = "font-weight:bold; color:dimgray;"), tags$br(),
          downloadButton("downloadMetadata", "Metadata"), tags$br(), tags$br(),
          tags$span("Expression matrices:", style = "font-weight:bold; color:dimgray;"), tags$br(),
          downloadButton("downloadRlogProtected", "rlog + ComBat (protected)"),
          downloadButton("downloadRlogUnprotected", "rlog + ComBat (unprotected)"),
          downloadButton("downloadRawCounts", "Raw counts"), tags$br(), tags$br(),
          tags$span("Differential expression:", style = "font-weight:bold; color:dimgray;"), tags$br(),
          downloadButton("downloadDeseq2", "DESeq2 results (primary)"),
          downloadButton("downloadHistorical", "Naive (rlog+ComBat+t-test)"), tags$br(), tags$br(),
          tags$span("Reference fasta:", style = "font-weight:bold; color:dimgray;"), tags$br(),
          tags$a(href = "https://grapedia.org/files-download/", "PN40024.v4", style = "color:dimgray;", target = "_blank"),
          bottom_space
        ),
        tabPanel("Data & code",
          tags$br(),
          tags$a(href = "https://github.com/vierocka/plant_immunity_Vitis", ">> All datafiles and scripts are on our GitHub.", style = "color:dimgray;", target = "_blank"), tags$br(),
          tags$a(href = "https://www.biorxiv.org/content/10.1101/2025.11.27.690962v2", ">> Please cite our bioRxiv preprint.", style = "color:dimgray;", target = "_blank"), tags$br(),
          tags$span("A revised manuscript was submitted to BMC Plant Biology on 16 December 2026 and is under review; the figures and Additional files named in this app follow that version.", style = "color:dimgray;"), tags$br(), tags$br(),
          tags$a(href = "https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1358055", ">> Raw RNA-seq reads: NCBI BioProject PRJNA1358055.", style = "color:dimgray;", target = "_blank"), tags$br(),
          tags$a(href = "https://doi.org/10.5281/zenodo.21623285", ">> Processed data (DESeq2 results, AlphaFold2-Multimer pairs, raw and ComBat-corrected counts, sample metadata): Zenodo 10.5281/zenodo.21623285.", style = "color:dimgray;", target = "_blank"),
          bottom_space
        )
      )
    )
  ),

  div(id = "bottomNav",
      actionButton("btnBack", "← Back", icon = icon("arrow-left")),
      actionButton("btnHome", "Home", icon = icon("house"))
  ),
  actionButton("backToTop", "⬆ Back to Top")
)

# ---------------------------------------------------------------------------
# Server
# ---------------------------------------------------------------------------
server <- function(input, output, session) {

  CDSes    <- readDNAStringSet("Vitis_vinifera.PN40024.v4.cds.all.fa")
  Proteins <- readAAStringSet("Vitis_vinifera.PN40024.v4.pep.all.fa")

  # ---- navigation: Home + one-step Back (top-level tab history) -----------
  observeEvent(input$goTo, updateTabsetPanel(session, "mainTabs", selected = input$goTo))
  observeEvent(input$btnHome, updateTabsetPanel(session, "mainTabs", selected = "homeTab"))

  nav_history <- reactiveVal(c("homeTab"))
  suppress_history <- reactiveVal(FALSE)
  observeEvent(input$mainTabs, {
    if (isTRUE(suppress_history())) { suppress_history(FALSE); return() }
    h <- nav_history()
    if (length(h) == 0 || utils::tail(h, 1) != input$mainTabs) nav_history(c(h, input$mainTabs))
  }, ignoreInit = TRUE)
  observeEvent(input$btnBack, {
    h <- nav_history()
    if (length(h) >= 2) {
      h <- h[-length(h)]
      target <- utils::tail(h, 1)
      nav_history(h)
      suppress_history(TRUE)
      updateTabsetPanel(session, "mainTabs", selected = target)
    }
  })

  # ------------------------------------------------------------------------
  # Search
  # ------------------------------------------------------------------------
  search_cols <- c("PN40024_genotype_ENSMBL_ID", "UniProt", "Athal.common.NAme",
                    "Athaliana_TAIR10_homolog", "TAIR10", "locus_tag")

  current_results <- reactiveVal(metadata[0, ])
  selected_gene <- reactiveVal(NULL)

  run_search <- function(query) {
    query <- trimws(query)
    selected_gene(NULL)
    if (nchar(query) == 0) { current_results(metadata[0, ]); return(invisible()) }
    # fixed=TRUE silently disables ignore.case in base grepl (with a warning) --
    # lowercase both sides instead for real case-insensitive substring matching.
    query_lc <- tolower(query)
    hits <- Reduce(`|`, lapply(search_cols, function(col) grepl(query_lc, tolower(metadata[[col]]), fixed = TRUE)))
    current_results(metadata[hits, ])
  }

  observeEvent(input$searchBtn, run_search(input$searchQuery))
  observeEvent(input$searchQuery, { if (nchar(trimws(input$searchQuery)) == 0) run_search("") }, ignoreInit = TRUE)
  observeEvent(input$ex1, { updateTextInput(session, "searchQuery", value = "LRIP1"); run_search("LRIP1") })
  observeEvent(input$ex2, { updateTextInput(session, "searchQuery", value = "SOBIR1"); run_search("SOBIR1") })
  observeEvent(input$ex3, { updateTextInput(session, "searchQuery", value = "Vitvi01g04416"); run_search("Vitvi01g04416") })
  observeEvent(input$ex4, { updateTextInput(session, "searchQuery", value = "WRKY48"); run_search("WRKY48") })

  output$searchHint <- renderUI({
    if (nrow(current_results()) == 0) {
      div(class = "info-panel", "Type a Vitis Ensembl ID (e.g. Vitvi01g04416), a UniProt ID, or an Arabidopsis gene symbol above and press Search.")
    } else {
      div(class = "section-label", sprintf("%d matching gene(s) / paralog(s)", nrow(current_results())))
    }
  })

  output$searchResults <- renderDT({
    d <- current_results()
    # The simplified E/U/D transcription-pattern code is intentionally left out
    # everywhere in this app -- it can disagree with the DESeq2 results shown
    # elsewhere, so DESeq2 is the single source of truth for DE calls here.
    datatable(
      d[, c("PN40024_genotype_ENSMBL_ID", "Athal.common.NAme", "UniProt", "TAIR10", "homology")],
      colnames = c("Vitis Ensembl ID", "Arabidopsis homolog", "UniProt", "TAIR10", "Homology %"),
      selection = "single", rownames = FALSE
    )
  }, server = TRUE)

  # `current_results()` is passed to datatable() as-is (no extra client-side
  # re-sort/filter of a DIFFERENT object), and with server=TRUE, DT reports
  # _rows_selected relative to that same original data frame's row order --
  # so indexing straight into current_results() is always correct, even when
  # multiple paralogs are returned (verified against Vitvi01g04416/LRIP1).
  observeEvent(input$searchResults_rows_selected, {
    row <- input$searchResults_rows_selected
    req(row)
    gid <- current_results()[row, "PN40024_genotype_ENSMBL_ID"]
    selected_gene(gid)
  })

  output$geneSelectedFlag <- renderText({ if (is.null(selected_gene())) "no" else "yes" })
  outputOptions(output, "geneSelectedFlag", suspendWhenHidden = FALSE)

  # ------------------------------------------------------------------------
  # Gene detail (static UI container above; only content is reactive)
  # ------------------------------------------------------------------------
  gene_row <- reactive({ req(selected_gene()); metadata[metadata$PN40024_genotype_ENSMBL_ID == selected_gene(), ] })

  output$geneHeaderText <- renderUI({
    req(selected_gene())
    r <- gene_row()
    h3(sprintf("%s%s", selected_gene(), if (nrow(r) && !is.na(r$Athal.common.NAme[1])) sprintf(" — %s", r$Athal.common.NAme[1]) else ""))
  })

  # Transcription_pattern (the simplified E/U/D code) is intentionally
  # excluded everywhere -- it can disagree with the DESeq2 results shown
  # elsewhere in this app, which is the single source of truth for DE calls.
  output$rowDetails <- renderTable({ gene_row()[, setdiff(names(gene_row()), "Transcription_pattern")] })

  output$UniprotLink <- renderUI({
    r <- gene_row(); req(nrow(r) > 0)
    tags$a(href = paste0("https://www.uniprot.org/uniprotkb/", r$UniProt[1], "/entry"), "UniProt link", target = "_blank")
  })
  output$Ncbiacc <- renderUI({
    r <- gene_row(); req(nrow(r) > 0)
    tags$a(href = paste0("https://www.ncbi.nlm.nih.gov/protein/", r$`GCA_030704535.1_NCBI_ID`[1]), "NCBI protein accession", target = "_blank")
  })
  output$TAIR10protLink <- renderUI({
    r <- gene_row(); req(nrow(r) > 0)
    tags$a(href = paste0("https://www.arabidopsis.org/results?mainType=general&searchText=", r$TAIR10[1], "&category=genes"), "TAIR10 link", target = "_blank")
  })

  output$downloadCDSseq <- downloadHandler(
    filename = function() paste0(selected_gene(), "_t001_CDS_Nt.fa"),
    content  = function(file) writeXStringSet(CDSes[grep(paste0(selected_gene(), "_t001"), names(CDSes))], file)
  )
  output$downloadProtseq <- downloadHandler(
    filename = function() paste0(selected_gene(), "_P001_AA.fa"),
    content  = function(file) writeXStringSet(Proteins[grep(paste0(selected_gene(), "_P001"), names(Proteins))], file)
  )

  # ---- Differential expression ---------------------------------------------
  deseq2_gene <- reactive({ req(selected_gene()); gene_query("deseq2_results", "gene", selected_gene()) })

  deseq2_gene_ordered <- reactive({
    d <- deseq2_gene(); req(nrow(d) > 0)
    d <- order_by_geno_time(d, "timing")
    d
  })

  output$deseq2Table <- renderTable({
    d <- deseq2_gene_ordered()
    out <- d[, c("genotype", "timing", "log2FC_apeglm", "padj_zero_null", "DE_primary")]
    out <- merge(out, batch_sensitivity_by_contrast[, c("genotype", "timing", "batch_sensitivity_class")],
                 by = c("genotype", "timing"), all.x = TRUE, sort = FALSE)
    out <- order_by_geno_time(out, "timing")
    out <- round_df(out, digits = 3, p_cols = "padj_zero_null")
    names(out) <- c("Genotype", "Timing (hpi)", "log2FC", "FDR", "DE", "Batch design")
    out
  })

  output$deseq2Plot <- renderPlot({
    d <- deseq2_gene_ordered()
    d$contrast <- factor(paste0(d$genotype, "_", d$timing, "h"), levels = paste0(d$genotype, "_", d$timing, "h"))
    d$Call <- ifelse(d$DE_primary, "DE (FDR<0.05, |log2FC|>1)", "not DE")
    ggplot(d, aes(x = contrast, y = log2FC_apeglm, fill = Call)) +
      geom_col() +
      geom_hline(yintercept = c(-1, 1), linetype = "dashed", color = "grey40") +
      scale_fill_manual(values = c("DE (FDR<0.05, |log2FC|>1)" = "firebrick", "not DE" = "grey70")) +
      labs(x = NULL, y = "log2FC (apeglm)", title = paste(selected_gene(), "vs. susceptible, by contrast")) +
      theme_bw(base_size = 12) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom", legend.title = element_blank())
  })

  output$batchGeneNote <- renderUI({
    req(selected_gene())
    w <- gene_query("batch_gene_wise_wald", "gene", selected_gene())
    l <- gene_query("batch_gene_wise_lrt", "gene", selected_gene())
    if (nrow(w) == 0) return(NULL)
    div(class = "info-panel",
        sprintf("Genome-wide batch-term significance for this gene (one model-wide term, same for all 9 contrasts): Wald FDR = %s, LRT FDR = %s.",
                fmt_p(w$padj[1]), if (nrow(l)) fmt_p(l$padj[1]) else "NA"),
        tags$br(),
        if (!is.na(w$padj[1]) && w$padj[1] < 0.05)
          tags$span(class = "batch-warning", "This gene still shows a statistically significant batch coefficient after correction.")
        else tags$span("No significant residual batch term detected for this gene."))
  })

  output$batchDesignTable <- renderTable({ batch_design_audit })

  # ---- Expression profiles --------------------------------------------------
  rlog_prot_row   <- reactive({ req(selected_gene()); gene_query("rlog_protected", "geneID", selected_gene()) })
  rlog_unprot_row <- reactive({ req(selected_gene()); gene_query("rlog_unprotected", "geneID", selected_gene()) })

  make_rlog_boxplot <- function(row, title) {
    req(nrow(row) > 0)
    vals <- as.numeric(row[1, SAMPLE_COLS])
    m <- t(matrix(vals, ncol = 12))
    colnames(m) <- SAMPLE_REPS
    par(mar = c(8, 3.5, 1.5, 1), mgp = c(2.5, 0.75, 0))
    boxplot(t(m), main = title, xaxt = "n", xlab = "", ylab = "rlog value", col = GENO_COLORS, names = GROUP_LABELS)
    axis(1, at = 1:12, labels = GROUP_LABELS, las = 2)
    for (i in 1:3) points(x = 1:12, y = m[, i], pch = rep(c(20, 17, 15), 4), cex = 1.25, col = "gray60")
  }
  output$BoxPlotProtected <- renderPlot({ make_rlog_boxplot(rlog_prot_row(), paste(selected_gene(), "— rlog + ComBat (protected)")) })
  output$BoxPlotUnprotected <- renderPlot({ make_rlog_boxplot(rlog_unprot_row(), paste(selected_gene(), "— rlog + ComBat (unprotected)")) })

  output$proteinUnprotTtest <- renderUI({
    p_row <- rlog_prot_row(); u_row <- rlog_unprot_row()
    req(nrow(p_row) > 0, nrow(u_row) > 0)
    pv <- as.numeric(p_row[1, SAMPLE_COLS]); uv <- as.numeric(u_row[1, SAMPLE_COLS])
    tt <- t.test(pv, uv, paired = TRUE)
    HTML(sprintf("Paired t-test, protected vs. unprotected rlog values across all 36 samples: t(%d) = %.2f, p = %s. %s",
      round(tt$parameter), tt$statistic, fmt_p(tt$p.value),
      if (tt$p.value < 0.05) "This gene's apparent expression level is sensitive to the ComBat covariate-protection choice."
      else "This gene's apparent expression level is not significantly affected by the ComBat covariate-protection choice."))
  })

  # ---- AED & PCA -------------------------------------------------------------
  output$aedGeneTable <- renderTable({
    req(selected_gene())
    d <- aed_top_contributors[aed_top_contributors$gene_id == selected_gene(), ]
    if (nrow(d) == 0) return(data.frame(Note = "Not among the major per-gene contributors to the expression distance in any of the 9 comparisons."))
    out <- round_df(d[, c("cell", "rank", "log2diff", "direction", "pct_of_total_AggrDiv", "cum_pct")])
    out$rank <- as.integer(out$rank)
    out
  })

  pca_table_for_method <- function(method_label) {
    req(selected_gene())
    d <- gene_query("pca_gene_loadings", "gene", selected_gene())
    d <- d[d$method == method_label, ]
    if (nrow(d) == 0) return(data.frame(Note = "No PCA loading found for this gene."))
    out <- do.call(rbind, lapply(1:6, function(i) {
      data.frame(PC = paste0("PC", i), Loading = d[[paste0("PC", i)]],
                 `Contribution %` = 100 * d[[paste0("PC", i)]]^2,
                 `Rank (of 26,169)` = as.integer(d[[paste0("PC", i, "_rank")]]), check.names = FALSE)
    }))
    out$Loading <- round(out$Loading, 3)
    out[["Contribution %"]] <- round(out[["Contribution %"]], 3)
    out
  }
  output$pcaProtectedTable   <- renderTable({ pca_table_for_method("protected") })
  output$pcaUnprotectedTable <- renderTable({ pca_table_for_method("unprotected") })

  output$pcaScatter12 <- renderPlot({ pca_scatter_plot("PC1", "PC2", "PC1 vs PC2") })
  output$pcaScatter34 <- renderPlot({ pca_scatter_plot("PC3", "PC4", "PC3 vs PC4") })

  # ---- Co-transcriptional module (collapsed behind a click) ----------------
  module_open <- reactiveVal(FALSE)
  observeEvent(input$showModuleBtn, module_open(!module_open()))
  network_requested <- reactiveVal(FALSE)
  observeEvent(input$showNetworkBtn, network_requested(TRUE))
  observeEvent(selected_gene(), { module_open(FALSE); network_requested(FALSE) })

  output$moduleDetailArea <- renderUI({
    req(module_open())
    tagList(
      tags$br(), tableOutput("moduleInfo_VitisID"),
      fluidRow(column(12, align = "left", tags$img(src = "legend.png", width = "350px"))),
      tags$br(),
      "The PCA plot of a co-transcriptional module is shown only if the focal gene was selected as differentially expressed ",
      "(FDR < 0.05 and |log₂FC| > 1; a selection rule, not a test of the fold-change threshold) in at least one of the nine comparisons with the susceptible control, and correlates positively with at least three other genes (Pearson r ≥ 0.8077, the 99.5th percentile of all pairwise correlations).",
      fluidRow(column(12, align = "center", imageOutput("VitisID_plot", width = "450px", height = "auto"))),
      tags$br(),
      h5("Co-transcriptional partners"), DTOutput("partners_VitisID"),
      fluidRow(column(12, align = "center", downloadButton("downloadCotrP", "Co-transcriptional partners (csv)"))),
      tags$hr(),
      actionButton("showNetworkBtn", "Show module network (top 20 co-transcriptional partners)", icon = icon("diagram-project")),
      uiOutput("networkArea")
    )
  })

  output$moduleInfo_VitisID <- renderTable({
    req(selected_gene())
    d <- module_info[module_info$geneID == selected_gene(), ]
    if (nrow(d) == 0) return(data.frame(Note = "No co-transcriptional module identified for this gene."))
    d <- round_df(d[, c("Pvals", "PearsonCorr", "Padj", "FDR")], p_cols = c("Pvals", "Padj", "FDR"))
    names(d) <- c("p-value", "Spearman rho (module PC1 vs. gene pattern)", "p adj (Bonferroni)", "FDR")
    d
  })

  output$VitisID_plot <- renderImage({
    req(selected_gene())
    svg_path <- paste0("www/", selected_gene(), "_module_PCA_CorrCutOff08.svg")
    src <- if (file.exists(svg_path)) svg_path else "www/NoPCA.svg"
    list(src = src, contentType = "image/svg+xml", width = 450)
  }, deleteFile = FALSE)

  partners <- reactive({
    req(selected_gene())
    cotr_path <- paste0("CotranscModules/", selected_gene(), "_info.csv")
    if (!file.exists(cotr_path)) return(NULL)
    CotrPart <- read.table(cotr_path, sep = "\t", header = TRUE)
    idx <- match(rownames(CotrPart), metadata$PN40024_genotype_ENSMBL_ID)
    cbind(PartnerGeneID = rownames(CotrPart), CorrelationWithFocalGene = round(CotrPart[, 1], 3),
          metadata[idx, c("UniProt", "Athal.common.NAme", "Athaliana_TAIR10_homolog", "homology")])
  })
  output$partners_VitisID <- renderDT({ partners() })
  output$downloadCotrP <- downloadHandler(
    filename = function() paste0(selected_gene(), "_cotranscrPartners.csv"),
    content  = function(file) write.csv(partners(), file, row.names = FALSE)
  )

  output$networkArea <- renderUI({
    req(network_requested())
    withProgress(message = "Building module network...", {
      path <- tryCatch(build_module_network_png(selected_gene(), metadata), error = function(e) NULL)
    })
    if (is.null(path)) return(div(class = "info-panel", "No network could be built for this gene."))
    tagList(tags$br(), imageOutput("moduleNetworkImg"))
  })
  output$moduleNetworkImg <- renderImage({
    req(selected_gene())
    list(src = file.path("www", "networks", paste0(selected_gene(), "_network.png")), width = 600)
  }, deleteFile = FALSE)

  # ---- AF2 structural tests: row click reveals per-model detail --------------
  af2_gene_pairs <- reactive({
    req(selected_gene())
    dbGetQuery(con, "SELECT * FROM af2_pairs WHERE geneA_gene_id = ? OR geneB_gene_id = ?", params = list(selected_gene(), selected_gene()))
  })
  af2_gene_models <- reactive({
    req(selected_gene())
    dbGetQuery(con, "SELECT * FROM af2_pair_models WHERE geneA_gene_id = ? OR geneB_gene_id = ?", params = list(selected_gene(), selected_gene()))
  })
  af2_pairs_display <- reactive({
    d <- af2_gene_pairs(); req(nrow(d) > 0)
    d$partner <- ifelse(d$geneA_gene_id == selected_gene(), d$geneB_gene_id, d$geneA_gene_id)
    d$partner_common_name <- ifelse(d$geneA_gene_id == selected_gene(), d$geneB_common_name, d$geneA_common_name)
    d
  })

  output$af2Summary <- renderUI({
    d <- af2_gene_pairs()
    if (nrow(d) == 0) return(div(class = "info-panel", "This gene was not part of the AlphaFold2-Multimer structural screen."))
    n_pass <- sum(d$Strict_5model_verdict == "PASS", na.rm = TRUE)
    div(class = "info-panel", sprintf("%d pair(s) tested; %d pass the strict criterion (ipTM ≥ 0.75 in all 5 models, ≥ 5 CA-CA contacts below 8 Å between residues with pLDDT ≥ 50, mean contact-filtered PAE < 10 Å). The single-model criterion is ipTM ≥ 0.70 in one model under the same contact rules. Results are reported in Additional file 18: Table S11; predictions are conditional on the v4 gene models, and the ten receptor interactions found with them were not reproduced with the longer models of newer annotations.", nrow(d), n_pass))
  })

  output$af2PairsTable <- renderDT({
    d <- af2_pairs_display()
    out <- round_df(d[, c("partner", "partner_common_name", "category", "ipTM_mean", "ipTM_min", "ipTM_max", "mean_iPAE", "Strict_5model_verdict")])
    names(out) <- c("Partner gene", "Partner name", "Category", "ipTM mean", "ipTM min", "ipTM max", "Mean iPAE", "Verdict")
    datatable(out, rownames = FALSE, selection = "single")
  }, server = TRUE)

  af2_selected_partner <- reactiveVal(NULL)
  observeEvent(input$af2PairsTable_rows_selected, {
    row <- input$af2PairsTable_rows_selected
    req(row)
    af2_selected_partner(af2_pairs_display()$partner[row])
  })
  observeEvent(input$af2CloseDetail, af2_selected_partner(NULL))
  observeEvent(selected_gene(), af2_selected_partner(NULL))

  output$af2ModelDetailArea <- renderUI({
    req(af2_selected_partner())
    tagList(
      tags$br(),
      fluidRow(
        column(10, h5(sprintf("Per-model detail: %s vs. %s", selected_gene(), af2_selected_partner()))),
        column(2, align = "right", actionButton("af2CloseDetail", label = NULL, icon = icon("xmark"), class = "close-icon-btn"))
      ),
      DTOutput("af2ModelsTable")
    )
  })
  output$af2ModelsTable <- renderDT({
    req(af2_selected_partner())
    d <- af2_gene_models()
    d$partner <- ifelse(d$geneA_gene_id == selected_gene(), d$geneB_gene_id, d$geneA_gene_id)
    d <- d[d$partner == af2_selected_partner(), ]
    req(nrow(d) > 0)
    out <- round_df(d[, c("category", "rank", "status", "ipTM", "pTM", "mean_pLDDT", "contact_filtered_mean_iPAE", "interface_contacts")])
    names(out) <- c("Category", "Model", "Status", "ipTM", "pTM", "Mean pLDDT", "Mean iPAE", "Interface contacts")
    datatable(out, rownames = FALSE)
  })

  # ---- Chitarrini 2020 --------------------------------------------------------
  output$chitarriniTable <- renderTable({
    req(selected_gene())
    d <- gene_query("chitarrini_deseq2", "gene", selected_gene())
    if (nrow(d) == 0) return(data.frame(Note = "No Chitarrini2020 result for this gene."))
    d <- round_df(d[, c("contrast", "log2FC_apeglm", "padj_zero_null", "DE_primary")], p_cols = "padj_zero_null")
    names(d) <- c("Contrast", "log2FC", "FDR", "DE")
    d
  })

  # ------------------------------------------------------------------------
  # Global view tab
  # ------------------------------------------------------------------------
  aed_study_selected <- reactiveVal(NULL)
  observeEvent(input$aedStudy, aed_study_selected(input$aedStudy))
  observeEvent(input$aedBackToOverview, aed_study_selected(NULL))
  output$aedStudyPicked <- renderText({ if (is.null(aed_study_selected())) "no" else "yes" })
  outputOptions(output, "aedStudyPicked", suspendWhenHidden = FALSE)

  gene_concentration_info <- info_icon(paste0(
    "Genes are ranked by their squared expression difference (largest first) and the table reports the cumulative % ",
    "of genes needed to reach 50/75/80/90/95% of the total distance for that contrast. A low % means the difference is ",
    "concentrated in a handful of genes; a high % means it is spread diffusely across the transcriptome."
  ), title = "What is gene concentration?")

  aed_study_notes <- list(
    Hadlik2026 = "This study's own 9 genotype×time comparisons against the susceptible reference.",
    Chitarrini2020 = "Independent public Rpv12-carrying dataset (ENA PRJEB28042), reprocessed through this project's own pipeline.",
    Shi2024 = "RUN1/RPV1 microvine dataset, 3 SRA sub-projects (Additional file 23: Table S14) — distance benchmark only, no per-gene DE table available.",
    Froussios2019 = "Arabidopsis Col-0 WT technical replicates (ArrayExpress E-MTAB-5446 / ENA ERP021226; Froussios et al. 2019, Bioinformatics 35:3372-3377) — an isogenic reference measuring purely technical/batch divergence, not grapevine biology. Included as a noise ceiling: AED values from real biological contrasts should generally exceed this."
  )

  output$aedStudyDetailArea <- renderUI({
    req(aed_study_selected())
    s <- aed_study_selected()
    tagList(
      hr(), h4(s), div(class = "info-panel", aed_study_notes[[s]]),
      if (s == "Hadlik2026") tagList(
        h5("AED scenarios"), DTOutput("aedSummaryTable"),
        h5("Gene concentration (9 contrasts × all-genes / DE-only)", gene_concentration_info), DTOutput("aedConcentrationOwnTable")
      ) else if (s == "Froussios2019") tagList(
        h5("Technical noise-ceiling summary"), DTOutput("froussiosSummaryTable"),
        h5("Gene concentration", gene_concentration_info), DTOutput("aedConcentrationExtendedTable")
      ) else tagList(
        h5("AED scenarios"), DTOutput("aedSummaryTable"),
        h5("Gene concentration", gene_concentration_info), DTOutput("aedConcentrationExtendedTable")
      )
    )
  })

  output$aedSummaryTable <- renderDT({
    req(aed_study_selected())
    d <- aed_summary_all_studies[aed_summary_all_studies$dataset == aed_study_selected(), ]
    validate(need(nrow(d) > 0, "No AED scenario summary available for this study."))
    datatable(round_df(d), rownames = FALSE)
  })
  output$aedConcentrationOwnTable <- renderDT({ datatable(round_df(aed_gene_concentration_own), rownames = FALSE) })
  output$aedConcentrationExtendedTable <- renderDT({
    req(aed_study_selected())
    d <- aed_gene_concentration_extended[aed_gene_concentration_extended$dataset == aed_study_selected(), ]
    validate(need(nrow(d) > 0, "No gene-concentration data available for this study."))
    datatable(round_df(d), rownames = FALSE)
  })
  output$froussiosSummaryTable <- renderDT({ datatable(round_df(froussios_aed_summary, p_cols = c("p_emp", "p_adj_fdr")), rownames = FALSE) })

  output$methodConcordanceTable <- renderDT({
    datatable(rename_historical_cols(order_by_geno_time(round_df(historical_vs_deseq2_concordance))), rownames = FALSE, caption = "Jaccard / concordance")
  })
  output$methodOverlapSummaryTable <- renderDT({ datatable(rename_historical_cols(round_df(historical_vs_deseq2_overlap_summary)), rownames = FALSE, caption = "Overlap by condition") })
  output$leftTailTable <- renderDT({
    datatable(rename_historical_cols(order_by_geno_time(round_df(method_leftail_enrichment, p_cols = "p_value"))), rownames = FALSE)
  })
  # Shorten batch-diagnostic column headers and wrap in a horizontally-
  # scrollable container -- the full names ("partial_R2_batch_given_condition"
  # etc.) were overflowing their half-width column and overlapping adjacent text.
  short_batch_pca_names <- function(df) {
    names(df) <- c("matrix" = "Matrix", "PC" = "PC", "variance_percent" = "Variance %",
                    "partial_R2_batch_given_condition" = "Partial R² (batch|condition)",
                    "F_batch_given_condition" = "F (batch|condition)",
                    "p_batch_given_condition" = "p (batch|condition)")[names(df)]
    df
  }
  output$batchPcaUnadjustedTable <- renderTable({ short_batch_pca_names(round_df(batch_pca_diagnostic_unadjusted, p_cols = "p_batch_given_condition")) })
  output$batchPcaResidualTable <- renderTable({ short_batch_pca_names(round_df(batch_pca_diagnostic_residual, p_cols = "p_batch_given_condition")) })
  output$batchGeneWiseSummaryTable <- renderTable({ batch_gene_wise_test_summary })
  output$batchSensitivityTable <- renderTable({ order_by_geno_time(batch_sensitivity_by_contrast)[, c("genotype", "timing", "batch_sensitivity_class")] })

  # ------------------------------------------------------------------------
  # Bulk downloads
  # ------------------------------------------------------------------------
  output$downloadMetadata <- downloadHandler(
    filename = function() "metadata.csv", content = function(file) write.csv(metadata, file, row.names = FALSE))
  output$downloadRlogProtected <- downloadHandler(
    filename = function() "Rlogs_ComBat_protected.csv", content = function(file) write.csv(dbReadTable(con, "rlog_protected"), file, row.names = FALSE))
  output$downloadRlogUnprotected <- downloadHandler(
    filename = function() "Rlogs_ComBat_unprotected.csv", content = function(file) write.csv(dbReadTable(con, "rlog_unprotected"), file, row.names = FALSE))
  output$downloadRawCounts <- downloadHandler(
    filename = function() "RawCounts.csv", content = function(file) write.csv(dbReadTable(con, "raw_counts"), file, row.names = FALSE))
  output$downloadDeseq2 <- downloadHandler(
    filename = function() "DESeq2_all_gene_results.csv", content = function(file) write.csv(dbReadTable(con, "deseq2_results"), file, row.names = FALSE))
  output$downloadHistorical <- downloadHandler(
    filename = function() "historical_method_all_gene_results.csv", content = function(file) write.csv(dbReadTable(con, "historical_results"), file, row.names = FALSE))

  session$onSessionEnded(function() { try(dbDisconnect(con, shutdown = FALSE), silent = TRUE) })
}

shinyApp(ui = ui, server = server)
