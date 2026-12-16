# Manuscript-to-code traceability

Every item of the BMC Plant Biology revision submitted on 16 December 2026 — five main figures and 23 Additional
files — with the script that produced it. The manuscript, the response letter and the Additional files themselves
are not in this repository.

**Status column.** *Verified* — script, input and output checked, and the script re-run at least once since the
result was written. *Present, not re-run* — script, input and output located and read, not re-executed.
*Descriptive* — no statistical test: a schematic, a summary table or field data.

## Main figures

| Figure | What it shows | Script | Test | Status |
|---|---|---|---|---|
| 1 | Experimental workflow: 4 genotypes × 3 time points × 3 plants, inoculation, sequencing, analysis | — (schematic) | none | Descriptive |
| 2 | Volcano panels, each resistant genotype against the susceptible control at the same time point | [`Figure_2_PanelD_volcano_grid.R`](02_Normalization_and_DGEA/DESeq2_classic/scripts/Figure_2_PanelD_volcano_grid.R) | DESeq2 Wald, BH-adjusted P < 0.05, with \|apeglm log2FC\| > 1 as the second selection criterion | Verified |
| 3 | AlphaFold2-Multimer predictions on PN40024 v4 models: network, comparison with tomato/Arabidopsis, EDS1 complexes, domains, promiscuity | [`Figure_4_rebuild.R`](06_PCNWA/combat_protected/scripts/Figure_4_rebuild.R) | five-model strict rule: ipTM ≥ 0.75 in all five, ≥ 5 contacts, mean contact PAE < 10 Å | Present, not re-run |
| 4 | Gene set enrichment of GO biological processes, resistant genotypes against the control | [`06_GSEA_fgsea.R`](08_GO_enrichment/scripts/06_GSEA_fgsea.R), [`12_figure_GSEA_dotplot.R`](08_GO_enrichment/scripts/12_figure_GSEA_dotplot.R) | fgsea, genes ranked by the DESeq2 statistic, BH over terms | Verified |
| 5 | 18 immunity-related genes: transcript levels (z-scores), STRING associations, summary table | [`Figure_5A_zscore_heatmap.R`](06_PCNWA/combat_protected/scripts/Figure_5A_zscore_heatmap.R), [`Figure_5_zscore_composite.R`](06_PCNWA/combat_protected/scripts/Figure_5_zscore_composite.R) | DESeq2 Wald with BH per cell; STRING combined score ≥ 0.4 (descriptive) | Verified |

## Additional files

| # | Label | What it answers | Script or folder | Status |
|---|---|---|---|---|
| 1 | Quality checks | the nine checks behind the data: batch, mapping, integrity, filter, replicates, network and screen robustness | [`01_QC_and_Filtering/`](01_QC_and_Filtering), [`03_AED/`](03_AED), [`06_PCNWA/`](06_PCNWA), [`PPIs/`](PPIs) | Verified |
| 2 | Table S1 | sequencing and read-mapping metrics of all 36 libraries | [`01_QC_and_Filtering/`](01_QC_and_Filtering) | Verified |
| 3 | Table S2 | genome-wide expression distances, all genotypes and time points | [`03_AED/analysis/`](03_AED/analysis) | Verified |
| 4 | Figure S3 | expression distances and principal components of the four genotypes | [`AED_figure2_redesign_draft.R`](03_AED/analysis/combat_protected/scripts/AED_figure2_redesign_draft.R), [`PCA_protected_ComBat.R`](02_Normalization_and_DGEA/DESeq2_classic/scripts/PCA_protected_ComBat.R) | Verified |
| 5 | Table S3 | Froussios et al. 2019 reprocessed: size factors and normalized expression | [`ST11_size_factors_and_expr_export.R`](Froussios_2019/ST11_size_factors_and_expr_export.R) | Present, not re-run |
| 6 | Figure S5 | gene contribution scores of PC1–PC4 | [`PCA_protected_ComBat.R`](02_Normalization_and_DGEA/DESeq2_classic/scripts/PCA_protected_ComBat.R) | Present, not re-run |
| 7 | Table S4 | the genes contributing most to PC1–PC4, with their enrichment | [`PCA_revision_contributions_associations.R`](02_Normalization_and_DGEA/DESeq2_classic/scripts/PCA_revision_contributions_associations.R), [`09_PCA_loadings_GSEA.R`](08_GO_enrichment/scripts/09_PCA_loadings_GSEA.R) | Verified |
| 8 | Table S5 | DESeq2 results for the 9,459 genes DE in at least one of nine comparisons | [`export_contrast_DESeq2_NB_BE_files.R`](02_Normalization_and_DGEA/DESeq2_classic/scripts/export_contrast_DESeq2_NB_BE_files.R) | Verified |
| 9 | Table S6 | do DEG counts vary by genotype, number of loci, time point or category? models A–F | [`DEGs_counts_global_tests_current_data.R`](05_transcriptional_dynamics/canonical_DESeq2/scripts/DEGs_counts_global_tests_current_data.R), [`tableS6_leave_one_out_sheet.py`](05_transcriptional_dynamics/canonical_DESeq2/scripts/tableS6_leave_one_out_sheet.py) | Verified |
| 10 | Table S7 | do the 0 hpi differences persist when the control at 6 or 24 hpi is the reference? | [`reference_time_retention.R`](02_Normalization_and_DGEA/DESeq2_classic/scripts/reference_time_retention.R), [`make_TableS13_reference_time.py`](02_Normalization_and_DGEA/DESeq2_classic/scripts/make_TableS13_reference_time.py) (legacy filename) | Verified |
| 11 | Figure S6 | the gene groups defined by shared transcriptional patterns | [`DEGs_counts_global_tests_current_data.R`](05_transcriptional_dynamics/canonical_DESeq2/scripts/DEGs_counts_global_tests_current_data.R) | Verified |
| 12 | Table S8 | DE genes across temporal categories and genotype-sharing groups | [`05_transcriptional_dynamics/canonical_DESeq2/`](05_transcriptional_dynamics/canonical_DESeq2) | Verified |
| 13 | Table S9 | cross-study comparison with Chitarrini et al. 2020 | [`Chitarrini_DE/`](02_Normalization_and_DGEA/Chitarrini_DE), [`DGEA_check_within_genotype_temporal.R`](02_Normalization_and_DGEA/Chitarrini_DE/scripts/DGEA_check_within_genotype_temporal.R) | Verified |
| 14 | Figure S7 | Chitarrini et al. samples: correlation and clustering after reprocessing | [`DGEA_check_mod.R`](02_Normalization_and_DGEA/DESeq2_classic/scripts/DGEA_check_mod.R) | Verified |
| 15 | Figure S8 | does the network survive other correlation thresholds? STRING support and WGCNA | [`SF6_network_robustness_rebuild.R`](06_PCNWA/string-db/scripts/SF6_network_robustness_rebuild.R) | Verified |
| 16 | Figure S9 | network density by genotype and by time point | [`SF7_rebuild.R`](06_PCNWA/combat_protected/scripts/SF7_rebuild.R) | Verified |
| 17 | Table S10 | network properties and modules at three thresholds | [`06_PCNWA/combat_protected/`](06_PCNWA/combat_protected), [`tableS9_module_sheet.py`](06_PCNWA/network_robustness/tableS9_module_sheet.py) | Verified |
| 18 | Table S11 | the AlphaFold2-Multimer screen, its promiscuity controls, domains, and the same loci in other annotations | [`PPIs/scripts/`](PPIs/scripts), [`PPIs/gene_models/`](PPIs/gene_models) | Present, not re-run |
| 19 | Table S12 | direct comparisons between the resistant genotypes | [`DGEA_resistant_pairwise.R`](02_Normalization_and_DGEA/DESeq2_classic/scripts/DGEA_resistant_pairwise.R), [`resistant_pairwise_workbook.py`](02_Normalization_and_DGEA/DESeq2_classic/scripts/resistant_pairwise_workbook.py) | Verified |
| 20 | Table S13 | gene set enrichment (GO and KEGG) of all contrasts | [`08_GO_enrichment/scripts/`](08_GO_enrichment/scripts), [`11_build_AdditionalFile_GO.py`](08_GO_enrichment/scripts/11_build_AdditionalFile_GO.py) | Verified |
| 21 | Field observations | field scores and historical photographs of the four lines | — (field data, no script) | Descriptive |
| 22 | Extended methods | the methods of every check in Additional file 1 | the scripts listed in row 1 | Verified |
| 23 | Table S14 | Shi et al. 2024 reprocessed: size factors and normalized expression | [`ST10_size_factors_and_expr_export.R`](Shi_2024/ST10_size_factors_and_expr_export.R) | Present, not re-run |

## Numbering notes

Three script names keep an older number: `Figure_2_PanelD_volcano_grid.R` writes Figure 2, `Figure_4_rebuild.R`
writes Figure 3, and `make_TableS13_reference_time.py` builds Table S7. The file names were left alone so that
the git history stays readable; the table above is the authority.

## Nothing traced

- **Figure 1** is a study-design schematic, expected to have no script.
- **Additional file 21** holds field observations and photographs taken by the field manager: data, not analysis.
- `07_exploratory_Splicing_junctions/` and `de_novo_assembly/` are exploratory and are not part of the submission.
