# Genotype-associated transcriptional differences among grapevine lines carrying single and pyramided *Rpv* resistance loci

Martin Hádlík, Miroslav Baránek, Kateřina Baránková, Viera Kovacova

Preprint: [bioRxiv](https://www.biorxiv.org/content/10.1101/2025.11.27.690962v2)  
Interactive app: [Grapevine Guardians — Unraveling Rpv Pyramidization's Impact on Immunity](https://vierakovacova.shinyapps.io/playing_with_immunity/)

> **Note:** the bioRxiv preprint linked above carries an earlier title and draft text.

> **Status:** submitted to BMC Plant Biology on 23 October 2026; major revision received 4 December 2026;
> revised version and point-by-point response submitted on 16 December 2026.

---

## Find it fast

| Looking for | Go to |
|---|---|
| which script made a figure or an Additional file of the paper | [TRACEABILITY_TABLE.md](TRACEABILITY_TABLE.md) |
| the order the analysis runs in, and what each step needs | [workflow/](workflow/README.md) — four Snakemake pipelines |
| the same four pipelines as a picture | [docs/subway/](docs/subway/README.md) |
| why a quality check was done and what it found | [Quality checks](#quality-checks-what-was-tested-and-what-came-out) below |
| a folder of this repository | [Repository](#repository) below |
| the data | [Data availability](#data-availability) below |

## Quality checks: what was tested and what came out

Each row is a check that a reviewer or we ourselves asked for. The full reasoning of each is in the numbered
sections further down, and the methods are in Additional file 22 of the paper.

| Check | Question | Result | Script |
|---|---|---|---|
| Sequencing batch | do the read-retention metrics differ between the two batches? | three of four metrics differ; both mates retained for 88–97% of pairs in every library | [`read_checks.R`](01_QC_and_Filtering/Batch_effects/read_checks.R) |
| Mapping efficiency | does mapping depend on genotype rather than batch? | genotype F = 2.10, p = 0.12; batch p = 2 × 10⁻⁴, time point p = 4 × 10⁻⁵ | [`read_checks.R`](01_QC_and_Filtering/Batch_effects/read_checks.R), [`mapping_rate_by_genotype.R`](01_QC_and_Filtering/mapping_rate_by_genotype/mapping_rate_by_genotype.R) |
| Normalization | which normalization and correction suits which analysis? | rlog + ComBat for correlation work, size factors for DE | [`Heteroscedasticity_check.R`](02_Normalization_and_DGEA/DESeq2_classic/scripts/Heteroscedasticity_check.R) |
| Mean–variance | is the correlation matrix homoscedastic? | rlog + ComBat ρ = −0.0368; size-factor + ComBat ρ = −0.6811 (variance falls as the mean rises) | [`Heteroscedasticity_check.R`](02_Normalization_and_DGEA/DESeq2_classic/scripts/Heteroscedasticity_check.R) |
| Residual batch | is any batch signal left after correction? | 19 genes with FDR < 0.05, none with \|log₂FC\| > 1 | [`Heteroscedasticity_check.R`](02_Normalization_and_DGEA/DESeq2_classic/scripts/Heteroscedasticity_check.R) |
| RNA integrity | is library quality uniform? | median TIN per library from coverage (RSeQC tin.py) | [`run_one_by_one.sh`](01_QC_and_Filtering/RNA_degradation/run_one_by_one.sh) |
| Fragments vs reads | did the 2023 counts count reads instead of pairs? | re-counted with `--countReadPairs`; DE conclusions unchanged | [`recount_read_pairs.sh`](01_QC_and_Filtering/recount_read_pairs/recount_read_pairs.sh), [`DESeq2_reads_vs_pairs.R`](01_QC_and_Filtering/recount_read_pairs/DESeq2_reads_vs_pairs.R) |
| Low-count filter | does the 15-read filter change the result? | checked across cutoffs | [`low_count_filter_check.R`](01_QC_and_Filtering/low_count_filter_check/low_count_filter_check.R) |
| Replicates | do the three plants per condition agree? | within-condition median Pearson r = 0.9965 vs 0.9866 between conditions | `02_Normalization_and_DGEA/` |
| Network threshold | does the network survive another correlation cutoff? | 8,485 / 7,299 / 4,252 modules at r ≥ 0.757 / 0.8077 / 0.8839; STRING enrichment holds at all three | [`SF6_network_robustness_rebuild.R`](06_PCNWA/string-db/scripts/SF6_network_robustness_rebuild.R) |
| Enrichment robustness | do the enriched terms depend on paralogs, small gene sets or batch? | paralog-collapse, few-gene and batch-association checks | [`08_GO_enrichment/scripts/`](08_GO_enrichment/scripts) |
| Promiscuity | does a protein pass with any partner? | SOBIR1 0/100, LRIP1 2/94 in the 100-protein panel; negative control 0 of 366 pairs | [`stickiness_panel_stats.py`](PPIs/stickiness_stats/stickiness_panel_stats.py) |
| Gene models | do the predictions survive other annotations? | none of the ten receptor pairs passed with the longer models of newer annotations | [`gene_model_cross_annotation.py`](PPIs/gene_models/gene_model_cross_annotation.py) |

## Repository

| Folder | Content |
|---|---|
| [`01_QC_and_Filtering/`](01_QC_and_Filtering) | mapping, counting, batch tests, RNA integrity, filter and mapping-rate checks |
| [`02_Normalization_and_DGEA/`](02_Normalization_and_DGEA) | DESeq2 (primary), the superseded t-test exploration, the Chitarrini cross-check |
| [`03_AED/`](03_AED) | genome-wide expression distance, its noise control and the external reference datasets |
| [`05_transcriptional_dynamics/`](05_transcriptional_dynamics) | DEG-count models, temporal categories, cross-genotype groups |
| [`06_PCNWA/`](06_PCNWA) | correlation network, modules and hubs, WGCNA comparison, STRING support |
| [`08_GO_enrichment/`](08_GO_enrichment) | topGO, fgsea, KEGG and STRING enrichment with their robustness checks |
| [`PPIs/`](PPIs) | AlphaFold2-Multimer screen, domains, promiscuity panel, gene-model comparison |
| [`Athaliana_homology/`](Athaliana_homology) | BLASTP homology to *Arabidopsis thaliana* |
| [`Chitarrini2020/`](Chitarrini2020), [`Shi_2024/`](Shi_2024), [`Froussios_2019/`](Froussios_2019) | external datasets, reprocessed with the same pipeline |
| [`data_files/`](data_files) | shared matrices and metadata used by several analyses |
| [`workflow/`](workflow/README.md), [`config/`](config), [`docs/subway/`](docs/subway/README.md) | the four pipelines, their settings and their maps |
| [`TRACEABILITY_TABLE.md`](TRACEABILITY_TABLE.md), [`ROADMAP.md`](ROADMAP.md) | paper item → script; project status and what is not tracked |
| [`07_exploratory_Splicing_junctions/`](07_exploratory_Splicing_junctions), [`de_novo_assembly/`](de_novo_assembly), [`qPCR/`](qPCR) | exploratory, not part of the submission |

---

## Overview

We generated 36 time-resolved transcriptomes from grapevine genotypes carrying *Rpv12*, *Rpv12+1* or *Rpv12+1+3* and a susceptible control (*Pinot Noir*), sampled at 0, 6 and 24 hours post-inoculation (hpi) with *Plasmopara viticola*. We analyzed differential expression and co-transcriptional networks and screened protein pairs with AlphaFold2-Multimer.

All three resistant genotypes already differed from the susceptible control at inoculation (0 hpi); genotype differences in the number of differentially expressed genes were largest at 6 hpi, and *Rpv12+1+3* changed least relative to its own 0 hpi state. At 0 hpi, the *Rpv12* genotype examined here had higher transcript levels of receptor-related genes (SOBIR1, *Arabidopsis* LRIP1 homologs) and of EDS1–SAG101–PAD4 family members than the susceptible control. A structural screen based on the PN40024 v4 gene models predicted ten receptor-associated interactions, but none was reproduced with longer gene models of the same loci from newer annotations; predicted EDS1 complexes with complete gene models were consistent with known complexes. The genotypes are not isogenic, so effects cannot be attributed to individual loci.

---

## Data availability

| Resource | Location |
|---|---|
| Raw RNA-seq | NCBI BioProject **PRJNA1358055** |
| Processed data (DESeq2 results, AF2-Multimer PPIs, raw/ComBat-corrected counts, sample metadata) | Zenodo [10.5281/zenodo.21623285](https://doi.org/10.5281/zenodo.21623285) |
| Reprocessed external datasets (Chitarrini 2020, Shi 2024, Froussios 2019 — size factors, normalized expression, DE results; Additional file 13: Table S9, Additional file 23: Table S14, Additional file 5: Table S3) | Zenodo [10.5281/zenodo.23579867](https://doi.org/10.5281/zenodo.23579867) (all supplementary tables) |
| Interactive Shiny app | https://vierakovacova.shinyapps.io/playing_with_immunity/ |
| All analysis scripts | This repository |

---

## Repository structure

```
plant_immunity_Vitis/
├── 01_QC_and_Filtering/
│   ├── Batch_effects/                       # Batch detection and normalization comparison
│   └── QualityChecks_Trimming_Mapping.sh
├── 02_Normalization_and_DGEA/
│   ├── DESeq2_classic/                      # Canonical DGEA (current primary method)
│   ├── rlog_combat_ttest_exploration/       # Historical method, superseded
│   ├── comparison_of_DESeq2_and_ttest/
│   ├── Chitarrini_DE/                       # External-dataset DGEA cross-check
│   ├── additional_tests/                    # winsorization_check/, noise_perturbation_nw/
│   └── exploratory_material/
├── 03_AED/                                  # genome-wide expression distance (AED in older file names)
│   ├── analysis/                            # combat_protected/, comparison/
│   ├── Chitarrini_AED/, Froussios_2019_AED/, Shi_2024_AED/
│   └── exploratory_material/
├── 05_transcriptional_dynamics/             # DEG-count models, temporal-pattern classification
│   ├── canonical_DESeq2/
│   └── exploratory_material/
├── 06_PCNWA/                                # Co-transcriptional network and module analysis
│   ├── combat_protected/, combat_unprotected/, WGCNA/, cross-comparison/, string-db/
│   ├── network_robustness/                  # Full validation battery
│   ├── additional_tests/
│   └── exploratory_material/
├── 07_exploratory_Splicing_junctions/       # Exploratory; not in the manuscript
├── PPIs/                                    # AlphaFold2-Multimer PPI screen (curated, brief)
├── de_novo_assembly/                        # Exploratory QC (unmapped-read characterization)
├── Athaliana_homology/                      # BLASTP homology to Arabidopsis thaliana
├── data_files/                              # Shared processed input/output data files
├── Froussios_2019/, Chitarrini2020/         # Raw-data folders: RAMSES download/map/count pipeline only
├── Shi_2024/                                 # raw-data folder + expression-distance validation
├── qPCR/                                    # qPCR validation of RNA-seq DEGs
├── jupyter_nb/                              # Python walkthrough (QC, normalization, DGEA, distances)
├── publication/                             # Quarto documentation (Vitis.qmd + section files)
└── TRACEABILITY_TABLE.md                    # Manuscript -> code traceability
```

> `shiny_local/` (the working copy of the Shiny app with its data files; the app source itself is published in `shiny_app/`), `articles/`, and `publication/` are present locally but excluded from the repository via `.gitignore`. `Alvarez-Urdiola2025/` (unrelated dataset, never used) and a 59GB read-degradation simulation study have been moved out of this repository entirely.

---

## Analysis pipeline

Four Snakemake pipelines, drawn as subway maps. Each map carries the tools, the settings and the checks that run
beside the main line; the Snakefile next to it is what actually runs. Sources and render commands are in
[docs/subway/](docs/subway/README.md).

**1. On the server — FASTQ to the count matrix** · [Snakefile](workflow/server_preprocessing/Snakefile)

[![Server pipeline: FASTQ to the count matrix](docs/subway/server_preprocessing_subway.png)](docs/subway/server_preprocessing_subway.svg)

**2. Locally — count matrix to the figures** · [Snakefile](workflow/local_analysis/Snakefile)

[![Local pipeline: count matrix to the figures](docs/subway/local_analysis_subway.png)](docs/subway/local_analysis_subway.svg)

**3. On a GPU node — protein pairs to interactions** · [Snakefile](workflow/server_structures/Snakefile)

[![Structure pipeline: protein pairs to interactions](docs/subway/server_structures_subway.png)](docs/subway/server_structures_subway.svg)

**4. One locus, four annotations — how much depends on the gene model** · [Snakefile](workflow/gene_models/Snakefile)

[![Gene-model pipeline: one locus, four annotations](docs/subway/gene_models_subway.png)](docs/subway/gene_models_subway.svg)

---

## ⚠️ Quality control and batch effect assessment — read this first

> **Why this matters:** Sequencing was performed in two batches. Many multi-batch RNA-seq studies skip proper batch validation. Here we provide a full step-by-step record of how batch effects were detected, quantified, and corrected — and why two different normalizations are used for different analyses.

---

### 1. Read mapping and gene counting (`01_QC_and_Filtering/`)

- Quality checks: **FastQC** v0.11.9
- Read trimming: **Trimmomatic** v0.39
- Mapping: **STAR** v2.7.10b to *Vitis vinifera* subsp. vinifera (ENSEMBL PN40024 v4; 35,134 annotated protein-coding genes) — version from the BAM headers and the Methods; the illustrative script header still names v2.7.4a
- Raw read counting: **featureCounts** (Subread v2.0.3); genes with < 15 total reads removed → **26,169 protein-coding genes** retained
- Annotation and ID conversion: BLAST blastP v2.12.0+

Script: `QualityChecks_Trimming_Mapping.sh`

---

### 2. Step 1 — Detecting batch effects from mapping statistics (`01_QC_and_Filtering/Batch_effects/`)

**Script: `read_checks.R`**

Before touching expression values, we tested whether the two sequencing batches produced systematically different read-mapping outputs. Four mapping-quality metrics were tested across all 36 libraries using GLMs with Benjamini–Hochberg FDR correction:

| Metric | FDR | Conclusion |
|---|---|---|
| Forward-only survived reads | **0.003** | Significant batch difference |
| Both mates survived (properly paired) | **0.004** | Significant batch difference |
| Reverse-only survived reads | **0.014** | Significant batch difference |
| Dropped (unmapped) reads | 0.077 | Not significant |

**Mapping efficiency (one model, `read_checks.R`):** quasibinomial GLM of the uniquely mapped-read proportion with batch, time point and genotype; genotype F = 2.10, p = 0.12 (batch p = 2 × 10⁻⁴, time point p = 4 × 10⁻⁵). Median uniquely mapped reads: susceptible 90.4%, *Rpv12* 92.1%, *Rpv12+1* 93.2%, *Rpv12+1+3* 94.3%. This replaces an earlier Gaussian GLM with replicate labels as a factor and a separate unmapped-read model.

**Interpretation:** Three of four metrics differed significantly between batches. Both mates were retained for 88–97% of read pairs in every library and dropped reads did not differ between batches, indicating high read-pair retention in both batches, but the differing forward/reverse-only and paired survival rates point to RNA fragmentation or library-preparation differences between batches. (2026-10-23: the FDRs of dropped and paired reads were swapped in earlier versions; recomputed in `read_checks.R`.) This confirmed that batch correction was necessary before any biological analysis.

---

### 3. Step 2 — Comparing normalization/batch-correction strategies (`01_QC_and_Filtering/Batch_effects/`)

**Script: `batch_effects.R`**

Seven normalization/batch-correction combinations were compared (Additional file 1, Figure S2): raw counts; size-factor normalization; size-factor normalization + ComBat, with genotype x timepoint supplied as protected covariates or without protection; rlog transformation; and rlog + ComBat, again with or without condition-protection.

Batch removal was quantified as the **Spearman correlation (ρ) between PC1 scores and batch assignment** — a high |ρ| means batch dominates the primary variance axis. Each PCA was run twice: colored by batch (to see technical structure) and by genotype × time (to see biological structure).

| Method | Spearman ρ (PC1 vs batch) |
|---|---|
| Raw counts | −0.640 |
| Size-factor normalization | −0.597 |
| Size-factor + ComBat, unprotected | −0.104 |
| **Size-factor + ComBat, condition-protected** | **−0.035** |
| rlog | −0.603 |
| rlog + ComBat, unprotected | −0.137 |
| **rlog + ComBat, condition-protected** | **−0.062** |

Condition-protected ComBat (genotype x timepoint supplied as covariates during batch-parameter estimation) most effectively removed batch structure in both normalization families and is the version used for all downstream analyses; both protected combinations preserved genotype-level biological separation.

**Why two normalizations are used for different analyses:**

| Analysis | Normalization | Reason |
|---|---|---|
| Genome-wide expression distance | Size-factor + log₂ + condition-protected ComBat | Preserves absolute expression amplitude; rlog shrinks large fold-changes |
| PCA, co-expression networks | rlog + condition-protected ComBat | Variance stabilized; homoscedastic; optimal for correlation structure |
| DGEA (canonical DESeq2) | Raw integer counts, `~batch + condition` design | DESeq2's own negative-binomial GLM models batch as a design covariate directly; does not use the ComBat-corrected matrices above at all (see §7) |

---

### 4. Step 3 — Confirming homoscedasticity (`02_Normalization_and_DGEA/DESeq2_classic/`)

**Script: `DESeq2_classic/scripts/Heteroscedasticity_check.R`**

After choosing our normalization strategies, we verified (on the condition-protected matrices used in all analyses) that rlog+ComBat data are genuinely variance-stabilized (a prerequisite for Pearson-correlation-based network analysis). Mean–variance relationships were tested both globally and per condition using Spearman and Pearson correlations:

| Metric (condition-protected ComBat; `results/heteroscedasticity_summary_protected.csv`) | rlog + ComBat | Size-factor + ComBat |
|---|---|---|
| Global Spearman r | **−0.037** (near zero) | −0.681 (strong dependence) |
| Global Pearson r | **−0.016** | −0.358 |
| Per-condition Spearman r (12 conditions) | −0.40 to 0.02 | −0.61 to −0.30 |
| Per-condition slope | −0.003 to 0.000 | −0.13 to −0.07 |

**Conclusion:** rlog+ComBat data are homoscedastic — mean expression does not predict variance — confirming they are appropriate for correlation-based analyses. Size-factor+ComBat data retain the expected mean–variance relationship, confirming they preserve the dynamic range needed for AED.

**Residual batch check:** Per-gene Wilcoxon and t-tests comparing batches after correction found 19 genes with FDR < 0.05, but none with |log₂FC| > 1. No biologically relevant batch signal remained.

### 5. Genome-wide expression distance (`03_AED/`)

The genome-wide expression distance is the mean squared gene-wise difference between two groups of samples (size-factor normalized, log₂, condition-protected ComBat), across all 26,169 genes. It is reported **descriptively**, without p-values: with three libraries per group, the same plants sampled at all time points and ComBat fitted with the condition labels as protected covariates, permutation p-values would be neither informative nor calibrated (an earlier version used a 220-triplet null; withdrawn). Values for this study and for three reprocessed external datasets are in Additional file 3: Table S2.

ComBat with protected covariates can overstate group separation in downstream analyses of the corrected matrix (Nygaard et al. 2016, *Biostatistics* 17:29–39); DESeq2 inference therefore uses raw counts with batch in the design (§7).

Script: `03_AED/analysis/combat_protected/scripts/` (see `03_AED/README.md` for the full within-genotype/cross-genotype/comparison structure).

### 6. Transcriptional noise and reference bias assessment (Additional file 4: Figure S3)

Genome-wide mean expression variance (size-factor-normalized, condition-protected-ComBat-corrected) was modeled as a function of major-resistance-locus dosage (0-3) and time. Neither a linear model (mean variance ~ dosage x time; F = 0.72, p = 0.63; dosage terms F = 0.99, p = 0.46) nor a 10,000-permutation test of the dosage slope (p = 0.76) found an association between between-replicate variance and locus dosage.

Script: `03_AED/analysis/combat_protected/scripts/SF3_rebuild.R` (panel C; panel B is the noise-injection check: synthetic noise produces distances about 40- to 280-fold smaller than those observed between genotypes)

### 7. Differential Gene Expression Analysis — DGEA (`02_Normalization_and_DGEA/DESeq2_classic/`)

Canonical DESeq2 negative-binomial model (`~ batch + condition`) on raw counts, apeglm-shrunken log2FC, zero-null Wald test with Benjamini–Hochberg FDR. DEGs defined as FDR < 0.05 and |apeglm log2FC| > 1. A total of **9,459 genes** were differentially expressed across all experimental conditions (Figure 2, Additional file 8: Table S5).

| Comparison | 0 hpi Up / Down | 6 hpi Up / Down | 24 hpi Up / Down |
|---|---|---|---|
| *Rpv12* vs Susc. | 2765 / 1359 | 681 / 822 | 1033 / 1660 |
| *Rpv12+1* vs Susc. | 2171 / 988 | 822 / 700 | 1088 / 1304 |
| *Rpv12+1+3* vs Susc. | 856 / 2101 | 1148 / 2729 | 1076 / 2357 |

Script: `02_Normalization_and_DGEA/DESeq2_classic/scripts/DGEA_check_mod.R`.
The original t-test/rlog+ComBat method (3,553-gene union) is superseded
and no longer used anywhere in the current analysis; preserved for
comparison only, in `02_Normalization_and_DGEA/rlog_combat_ttest_exploration/`
and `02_Normalization_and_DGEA/comparison_of_DESeq2_and_ttest/`.

**Direct comparisons between the resistant genotypes** (`DESeq2_classic/scripts/DGEA_resistant_pairwise.R`; same fit, all 36 samples, `~ batch + condition`, reference level changed per contrast; results in `02_Normalization_and_DGEA/Rpv12_vs_Rpv12+1/`, `Rpv12_vs_Rpv12+1+3/`, `Rpv12+1_vs_Rpv12+1+3/`; workbook `DESeq2_classic/results/DGEA_reanalysis/resistant_pairwise_DESeq2.xlsx` = Additional file 19: Table S12, built by `resistant_pairwise_workbook.py`). DE = FDR < 0.05 and |apeglm log2FC| > 1:

| Comparison | 0 hpi | 6 hpi | 24 hpi |
|---|---|---|---|
| *Rpv12* vs *Rpv12+1* | 2,554 | 1,113 | 2,049 |
| *Rpv12* vs *Rpv12+1+3* | 6,285 | 817 | 4,203 |
| *Rpv12+1* vs *Rpv12+1+3* | 6,150 | 2,013 | 2,271 |

Checks built into the script: exact reproduction of the canonical vs-susceptible fits; identical MLE fold changes when the same contrast is read from a different reference level; antisymmetry of the reversed contrast; sign agreement with normalized counts. Genes with zero counts in both groups get FDR = NA; a few genes whose fit depends on the reference level (IRLS convergence, ≤ 0.1%) are flagged `numerically_unstable` and excluded from `DE_both_directions`. All three 0 hpi comparisons lie within sequencing batch 1.

### 8. Gene categorization and transcriptional dynamics (`05_transcriptional_dynamics/`)

Each DEG was assigned a temporal-response category (per genotype) and a cross-genotype group (identical pattern shared). DEG counts were summarized with negative binomial GLMs (Models A–E) and, for proportions of each group's gene pool, a quasibinomial GLM (Model F) (Additional file 9: Table S6; Additional file 10: Table S7). These are exploratory summaries: genes, not biological replicates, are the counted units, so the p-values do not reflect replicate-level uncertainty.

**Temporal categories:**

| Code | Category | Definition |
|---|---|---|
| IEV | Initial Expression Variation | DE at 0 hpi, or 0 and 6 hpi |
| ER | Early Response | DE at 6 and 24 hpi |
| TSR | Transient Stress Response | DE at 6 hpi only |
| LR | Late Response | DE at 24 hpi only |
| SCh | Sustained Change | DE at all three time points |
| CP | Complex Patterns | All other multi-timepoint patterns |

**Cross-genotype groups:**

| Group | Definition |
|---|---|
| I | Shared across all 3 genotypes |
| II | Shared by *Rpv12* and *Rpv12+1* |
| III | Shared by *Rpv12+1* and *Rpv12+1+3* |
| IV | Shared by *Rpv12* and *Rpv12+1+3* |
| Va / Vb / Vc | Specific to *Rpv12* / *Rpv12+1* / *Rpv12+1+3* |
| VI | Complex patterns across genotypes (4,221 genes; excluded from Models E–F) |

Scripts: `05_transcriptional_dynamics/canonical_DESeq2/scripts/DEGs_counts_global_tests_current_data.R` (current, canonical version — `DEGs_counts_global_tests.R` and `proportions_exploratory_analysis.R`, the scripts previously cited here, are now in `05_transcriptional_dynamics/exploratory_material/`, superseded)

### 9. Pearson Correlation Network and module analysis — PCNWA (`06_PCNWA/`)

Co-transcriptional modules were built for each of the **9,459 canonical DESeq2 DE genes** as anchor: the anchor plus every gene of the full **26,169-gene matrix** positively correlated with it at r >= 0.8077 (Pearson, rlog + condition-protected ComBat), provided at least three such partners were found. The threshold is the top 0.5th percentile (99.5th percentile) of the 342,395,196 unique pairwise correlations among all 26,169 detected genes.

**Key results** (see `06_PCNWA/network_robustness/README.md` for the full validation battery this summarizes):

- Thresholds: with all 9,459 DE genes as anchors, r ≥ 0.757 / 0.8077 / 0.8839 (top 1% / 0.5% / 0.1%) give 8,485 / 7,299 / 4,252 modules (≥ 3 partners; no module-trait test). Network edges are enriched for STRING v12.0 support over random pairs at all thresholds, increasingly with stringency: all evidence 2.0 / 2.4 / 3.4-fold, experimental only 2.8 / 3.2 / 5.9-fold, without text-mining/database 2.6 / 3.1 / 4.9-fold (Additional file 14: Figure S7; `06_PCNWA/network_robustness/15_*`, `16_*`).
- Module PC1 explains 85% of within-module variance on average (genome-wide WGCNA modules: 61%); 13.7–17.5% of modules show elevated STRING scores in a size-matched permutation test (5% expected).
- Noise perturbation, on the primary matrix (rlog, condition-protected ComBat, 9,459 DEGs, 938,485 edges at r ≥ 0.8077): edge recall 99.6% at 0.5% per-gene Gaussian noise and 95.3% at 5% (Jaccard 0.993 and 0.929; 200 replicates per level). On DESeq2 Pearson residuals: 99.4% and 93.1%.
- Classical WGCNA (genome-wide) gives 53 modules, two of which hold 5,499 and 3,896 genes — too broad for the single-anchor neighborhoods used to select pairs for structural screening.
- Network density: no association with locus dosage or time point (Additional file 16: Figure S9). Per-genotype density follows the same order as within-genotype temporal change (expression distance), as expected for nine-sample networks dominated by time-point means, so the two measures are not independent. A fixed r threshold has a different null exceedance rate at different n (r ≥ 0.8077: about 0.4% at n = 9, 0.07% at n = 12), so densities are compared only within one network type.

Scripts: `06_PCNWA/combat_protected/`, `06_PCNWA/combat_unprotected/`, `06_PCNWA/network_robustness/`, `06_PCNWA/string-db/` (see `06_PCNWA/README.md` for the full subfolder map).

### 10. AlphaFold2-Multimer / ColabFold PPI screen (`PPIs/`)

Protein pairs selected from the co-transcriptional modules above were screened with AlphaFold2-Multimer via ColabFold (`colabfold_batch --model-type alphafold2_multimer_v3 --num-models 5 --num-recycle 3`). The five models are produced by the five AlphaFold2-Multimer parameter sets from a shared MSA. A pair passes the strict criterion if all five models have ipTM ≥ 0.75, ≥ 5 interface contacts, and the mean contact-filtered PAE across the five models is < 10 Å.

**Results** (Additional file 18: Table S11; Figure 3):

- With the **PN40024 v4 gene models**, **10 pairs outside known complexes** passed, alongside 44 pairs within the known EDS1–SAG101–PAD4 family (positive controls), 10 pairs flagged and excluded as promiscuous, and 192 pairs with partial (not five-model) support.
- **SOBIR1** (Vitvi17g00964): Vitvi09g04548 (LRR RLP), Vitvi09g01951 (RGI1) and **LRIP1** (Vitvi09g04475). SOBIR1–LRIP1: ipTM 0.77–0.81; mean contact-filtered PAE 7.80 Å (four models < 10 Å, one 18.7 Å).
- **LRIP1**: RLP34 (Vitvi01g04419), Vitvi01g04416, MRH1 (Vitvi19g00098) and SOBIR1.
- **EDS1** (Vitvi17g04216): SAG101-like paralogs and PAD4 (Figure 3C).
- **Negative control** (pre-specified): 0 of 366 pairs (four TF hubs and their co-expression partners) passed.
- **Promiscuity panel** (100 candidates: 80 receptor-family, 20 background): SOBIR1 0/100, LRIP1 2/94.
- **Gene-model dependence** (Additional file 18: Table S11, sheets `gene_models_network`, `gene_models_43`, `AF2_rerun_gene_models`, `gene_models_loci`): seven of the nine network genes have v4 models shorter than their *Arabidopsis* homologs. Predicted again with the longest model of each locus from the GenBank/RefSeq annotations of the T2T assembly (GCA/GCF_030704535.1), none of the ten pairs passed (eight without a consistent interface; RGI1–SOBIR1 and Vitvi09g04548–SOBIR1 weakened). The longer models are themselves unverified (BLASTP identity to v4 55–87% at loci with near-identical genome sequence; the LRIP1 and BAK1 models are uncertain). EDS1–SAG101/PAD4 pairs with complete v4 models all passed. These four sheets are built by the scripts in `PPIs/gene_models/`.

**SOBIR1–LRIP1 interface by domain** (`PPIs/scripts/interface_domain_map.py`; output `PPIs/full_example/SOBIR1_LRIP1_interface_residues_by_domain.tsv`): in all five models the confident interface (contact PAE 2.3–3.8 Å) lies on the SOBIR1 extracellular LRR region (residues ~185–209); no contacts involve the transmembrane helix. Kinase-domain contacts occur in all models but with PAE 20–26 Å; they are low-confidence and topologically implausible for a membrane pair, and they account for the 18.7 Å model. The grapevine LRIP1 v4 model (410 aa, P001) lacks a signal peptide and corresponds to residues ~363–770 of *Arabidopsis* LRIP1, i.e. a fragment; this interface was not predicted with the 1,053-aa RefSeq model.

Domain architecture (genome-wide HMMER v3.3.2 / Pfam-A; strict filter: independent E-value and best non-overlapping hit) is given for the genes in Figure 3A/C in Figure 3D and Additional file 18: Table S11.

The full ColabFold run was performed on an HPC cluster; per-model output for all pairs is not kept here (too large; available on request). `PPIs/` provides the curated results (`results/Supplementary_Table_8.xlsx` = Additional file 18: Table S11), a generic install-to-run script, and one worked example (SOBIR1 × LRIP1: input FASTAs and the interface-residue table; model files available on request) — see `PPIs/README.md`.

### 11. Arabidopsis homology (`Athaliana_homology/`)

BLASTP (e-value < 1 × 10⁻⁶) against TAIR10 proteins to assign functional annotations to *Vitis vinifera* genes.

Scripts: `Athal_homologs.sh`, `call_homologs_Athal_Vvit.sh`, `qVvin_refAthalProt_blP.sh`, `Athal_tair_proteinID_homologsSearch.sh`

### 12. Splicing junctions (`07_exploratory_Splicing_junctions/`)

Exploratory analysis of splice junction counts from STAR alignments. Results not included in the final paper but scripts retained for completeness.

Scripts: `combine_SJ_csv_files.R`, `GLM_genotype_time_vs_SJs.R`, `SJs_counts_fromSTARalign_filtering_overview.sh`

### 13. Interactive Shiny application (`shiny_app/`)

R Shiny app serving the per-gene results of this repository: identifier crosswalk and sequence downloads, DESeq2 differential expression, expression profiles under both ComBat tracks, genome-wide expression distance and PCA, co-transcriptional modules with their network figure, the AlphaFold2-Multimer screen, and the external Chitarrini et al. comparison. Deployed at https://vierakovacova.shinyapps.io/playing_with_immunity/.

Scripts: `app.R` (UI and server), `build_module_network.R` (module network figure). The app reads a DuckDB database built from the result tables of this repository and the deposited matrices; that database and the reference FASTA files are not in the repository (see `shiny_app/README.md`).

---

## Analyses added for the December 2026 revision

Each folder holds the script, its log and session info, and the summary table that entered the manuscript or an
Additional file. Bulk per-library and per-run outputs are not tracked; the `.gitignore` names the script that
regenerates each one.

| Folder | Question it answers |
|---|---|
| `01_QC_and_Filtering/recount_read_pairs/` | fragment (read-pair) counts with `featureCounts --countReadPairs`, and whether DE results change against the 2023 read-level counts |
| `01_QC_and_Filtering/RNA_degradation/` | RNA integrity per library from coverage (RSeQC `tin.py`, DegNorm coverage); median TIN per library |
| `01_QC_and_Filtering/low_count_filter_check/` | sensitivity of the results to the low-count filter |
| `01_QC_and_Filtering/mapping_rate_by_genotype/` | whether mapping efficiency differs by genotype (reference-bias check) |
| `02_Normalization_and_DGEA/DESeq2_classic/results/DGEA_reanalysis/` | persistence of the 0 hpi differences against later susceptible-control references; overlap of susceptible 24 hpi with resistant 0 hpi |
| `02_Normalization_and_DGEA/presence_absence/` | genes present in one genotype and absent in another |
| `02_Normalization_and_DGEA/Chitarrini_DE/` (new runs) | inoculation effect separated from the time effect; pathogen-specific markers against mock time points |
| `05_transcriptional_dynamics/within_genotype_time/` | within-genotype changes over time, and a circadian-clock covariate sensitivity check |
| `05_transcriptional_dynamics/opposite_directions/` | genes changing in opposite directions between genotypes |
| `06_PCNWA/WGCNA/` (new runs) | WGCNA modules and hub genes, agreement with the hub-anchored network, trait coherence |
| `06_PCNWA/combat_protected/` (Figure 5) | z-score transcript-level panel of the 18 immunity-related genes |
| `08_GO_enrichment/` | topGO ORA, fgsea GSEA, KEGG and STRING enrichment, paralog-collapse and term-robustness checks, batch association of the plotted terms |
| `Froussios_2019/` (new runs) | reference magnitude from an isogenic pair: DE between two experiments of the same clone, with and without the outlier sample |

## Main figures

| Figure | Content | Script |
|---|---|---|
| **Figure 1** | Experimental workflow: 4 genotypes x 3 time points x 3 biological replicates (36 libraries), inoculation, RNA isolation, sequencing, analysis | - |
| **Figure 2** | Volcano plots, 3 resistant genotypes x 3 time points against the susceptible control at the same time point (BH-adjusted P < 0.05 and \|apeglm-shrunken log2FC\| > 1) | `02_Normalization_and_DGEA/DESeq2_classic/scripts/Figure_2_PanelD_volcano_grid.R` |
| **Figure 3** | AlphaFold2-Multimer predictions based on PN40024 v4 gene models: (A) nine-gene SOBIR1/LRIP1 network (not reproduced with longer gene models), (B) comparison with the tomato LeEIX1/LeEIX2-SlSOBIR1-BAK1 and *Arabidopsis* LRIP1-SOBIR1 systems, (C) EDS1 network, (D) Pfam domains, (E) promiscuity panel | `06_PCNWA/combat_protected/scripts/Figure_4_rebuild.R` |
| **Figure 4** | Gene set enrichment analysis of GO biological processes in the resistant genotypes against the susceptible control | `08_GO_enrichment/scripts/06_GSEA_fgsea.R`, `08_GO_enrichment/scripts/*_dotplot*.R` |
| **Figure 5** | 18 immunity-related genes: (A) transcript levels (z-scores), (B) STRING functional-association network, (C) summary table | `06_PCNWA/combat_protected/scripts/Figure_5_zscore_composite.R`, `Figure_5A_zscore_heatmap.R` |

The October 2026 figure numbering differed (the expression-distance/PCA figure was then Figure 2); the figure files in
this repository are named after the scripts that build them, not after the figure numbers.

## Additional files (BMC Plant Biology, revision of 16 December 2026)

| Additional file | Label | Content |
|---|---|---|
| 1 | Quality checks | Quality checks of the RNA-seq data, further results on genome-wide expression distances, robustness of the co-transcriptional network, and checks of the structural… |
| 2 | Table S1 | Summary of sequencing and read-mapping quality metrics for all 36 RNA-seq libraries. |
| 3 | Table S2 | Genome-wide expression distance results, sheets 1–4 computed from condition-protected, batch-corrected, size-factor-normalized expression values of this study (the… |
| 4 | Figure S3 | Genome-wide expression distances and principal component analysis of the four genotypes. |
| 5 | Table S3 | Per-sample DESeq2 size factors and the resulting log2(size-factor-normalized counts + 1) expression values for the reprocessed Froussios et al. [40] dataset. |
| 6 | Figure S5 | Gene contribution scores for the first four principal components of the rlog-transformed, condition-protected ComBat-corrected expression matrix (PC1 40.3%, PC2… |
| 7 | Table S4 | Genes most strongly contributing to the first four principal components (PC1-PC4) of the rlog-transformed, batch-corrected (condition-protected ComBat) expression… |
| 8 | Table S5 | Differential expression results for the 9,459 genes differentially expressed in at least one of the nine comparisons of a resistant genotype with the susceptible… |
| 9 | Table S6 | Statistical models testing whether differentially expressed gene (DEG) counts vary by genotype, resistance-locus dosage, time point, temporal-response category,… |
| 10 | Table S7 | Persistence of the differences at 0 hpi when the susceptible control at 6 or 24 hpi is the reference. |
| 11 | Figure S6 | Overview of the gene groups defined by shared transcriptional patterns across genotypes. |
| 12 | Table S8 | Overview of differentially expressed genes distributed across temporal transcriptional categories and genotype-sharing groups. |
| 13 | Table S9 | Cross-study comparison of this study's Rpv12 transcriptional response with the independently generated Chitarrini et al. [28] dataset. |
| 14 | Figure S7 | Chitarrini et al. [28] reprocessed samples. |
| 15 | Figure S8 | Robustness of the co-transcriptional network's correlation-threshold choice. |
| 16 | Figure S9 | Network density by genotype and by time point. |
| 17 | Table S10 | Co-transcriptional network properties (rlog-transformed, condition-protected ComBat-corrected values; positive correlations only). |
| 18 | Table S11 | Results of the AlphaFold2-Multimer protein–protein interaction screen based on PN40024 v4 gene models, promiscuity controls, domain architecture of predicted… |
| 19 | Table S12 | Direct comparisons between the resistant genotypes. |
| 20 | Table S13 | Gene set enrichment analysis (GO biological processes and KEGG pathways) of all contrasts. |
| 21 | Field observations | Field observations and historical photographs of the four grapevine lines |
| 22 | Extended methods | Methods of the quality checks reported in Additional file 1. |
| 23 | Table S14 | Per-sample DESeq2 size factors and the resulting log2(size-factor-normalized counts + 1) expression values for the reprocessed Shi et al. [38] dataset. |

Additional file 1 contains Figures S1, S2 and S4; Additional file 22 holds the methods behind it.
All supplementary tables: Zenodo [10.5281/zenodo.23579867](https://doi.org/10.5281/zenodo.23579867).

---

## License

<a rel="license" href="http://creativecommons.org/licenses/by/4.0/"><img src="https://i.creativecommons.org/l/by/4.0/88x31.png" alt="Creative Commons Licence" style="border-width:0"/></a><br />This work is licensed under a <a rel="license" href="http://creativecommons.org/licenses/by/4.0/">Creative Commons Attribution 4.0 International License</a>.
