# 08_GO_enrichment

GO Biological Process (BP) over-representation of the DEG sets. Added 2026-12-07 for the BMC Plant Biology
revision: Reviewer 2 asked for GO/KEGG enrichment and WGCNA hub genes ("the data analysis is relatively
shallow").

Run everything from `plant_immunity_Vitis/`:

```
Rscript 08_GO_enrichment/scripts/01_build_GO_annotations.R
Rscript 08_GO_enrichment/scripts/02_topGO_enrichment.R 6                 # 6 = cores (~25 min)
Rscript 08_GO_enrichment/scripts/03_paralog_collapse_sensitivity.R 6     # ~25 min
Rscript 08_GO_enrichment/scripts/04_STRING_API_enrichment.R              # internet; ~8 min; raw JSON cached
Rscript 08_GO_enrichment/scripts/05_KEGG_enrichment.R                    # internet on first run; KEGG snapshot cached
```
`scripts/tair_gaf_parser.R` = shared TAIR GAF parser (also used by
`Froussios_2019/froussios2019_GO_BP_enrichment_v2.R` and
`02_Normalization_and_DGEA/Chitarrini_DE/scripts/GO_concordant_shared_genes_v2.R`).

## Inputs

| What | File |
|---|---|
| DESeq2, resistant vs susceptible (9 contrasts, all genes) | `02_Normalization_and_DGEA/DESeq2_classic/results/DGEA_reanalysis/DESeq2_all_gene_results.csv` |
| DESeq2, resistant vs resistant (Table S11; 3 pairs x 3 time points, all genes) | `02_Normalization_and_DGEA/Rpv12*_vs_Rpv12*/DGEA_*_deseq2_NB_BE_model.csv` |
| Arabidopsis homolog per v4 gene | `data_files/26169genes_with_AthalHomologs_allIDs_exprPatterns_TAIR10ids.csv` (column `locus_tag`) |
| TAIR GO annotation (GOC GAF 2.2, generated 2026-05-21) | `../reference/Arabidopsis_GO/tair.gaf.gz` |
| STRING v12.0 per-protein terms and aliases, *Vitis vinifera* 29760 and *A. thaliana* 3702 (downloaded 2026-12-07 from stringdb-downloads.org) | `06_PCNWA/string-db/raw_data/{29760,3702}.protein.{enrichment.terms,aliases}.v12.0.txt.gz` |
| v4 gene to UniProt | `06_PCNWA/string-db/results/26169genes_conversions_gene_protein_IDs.tsv` |

DE call = canonical manuscript definition: BH FDR < 0.05 and |apeglm log2FC| > 1, model `~ batch + condition`.
The scripts check the DE counts of all 18 contrasts against the exported files and the group totals
(I 338, II 471, III 182, IV 254, Va 1487, Vb 1030, Vc 1476, VI 4221) before running.

## Annotation sources (three, run in parallel as a robustness check)

| Source | Route | v4 genes with >= 1 BP term | DEGs |
|---|---|---|---|
| TAIR_GAF | closest Arabidopsis homolog -> TAIR GAF | 16,215 (62.0%) | 5,853 / 9,459 |
| STRING_Athal | closest Arabidopsis homolog -> STRING 3702 GO | 17,304 (66.1%) | 6,315 |
| STRING_Vitis | v4 gene -> UniProt -> STRING 29760 protein -> GO (native grapevine) | 20,819 (79.6%) | 7,526 |

GAF note: in the GOC GAF 2.2, the 47,548 rows from DB "TAIR" (mostly IBA) carry `locus:NNNN` in column 2 and
mostly a gene symbol in column 3. The earlier GO scripts (`Froussios_2019/froussios2019_GO_BP_enrichment.R`,
`02_Normalization_and_DGEA/Chitarrini_DE/scripts/DGEA_check_within_genotype_temporal.R`, ST8/ST9 GO sheet) read
column 2 only and lost these rows (52.6% instead of 62.0% gene coverage). Here the AGI is read from columns 2, 3, 11,
or recovered via the row's UniProt accession (36,828 of 37,300 rows). "NOT" qualifiers and ND evidence are excluded.
The earlier scripts and tables were NOT changed; corrected copies were written on 2026-12-07 as `_v2`:
`Froussios_2019/froussios2019_GO_BP_enrichment_v2.R` (outputs `*_v2.tsv`) and
`02_Normalization_and_DGEA/Chitarrini_DE/scripts/GO_concordant_shared_genes_v2.R` (outputs
`GO_BP_concordant_shared_genes_batch_model_v2.csv`, `GO_BP_concordant_v1_vs_v2.csv`, and
`BMC_PlantBiology/Supplementary_tables/Additional_file_13_TableS8_v2.xlsx` with sheet 5 replaced).

## Gene sets

* `vsSusc`: each resistant genotype vs susceptible at 0/6/24 hpi; all, up (higher in resistant), down.
* `RvsR`: Rpv12 vs Rpv12+1, Rpv12 vs Rpv12+1+3, Rpv12+1 vs Rpv12+1+3 at 0/6/24 hpi; all, up_in_first, up_in_second.
* `group`: Groups I-IV, Va-Vc, VI (identical-pattern rule, 2026-10-15 grouping fix); `allDE`: all 9,459 DEGs.
* Universe: genes with non-NA adjusted p in that contrast (groups/allDE: in any vs-susceptible contrast), restricted
  by topGO to annotated genes.

## Test

topGO 2.64.0, Fisher exact test, `nodeSize = 10`; algorithms `weight01` (p reported unadjusted, as recommended by
the topGO authors) and `classic` with BH-FDR across all tested terms of the run. Reported: enriched terms with
classic FDR < 0.05 or weight01 p < 0.01. Sets with < 10 annotated DE genes are skipped.

## Outputs (`results/`)

* `annotations/gene2GO_BP_<source>.tsv`, `annotations/annotation_coverage.csv`
* `topGO/full/<source>__<family>__<set>__<direction>.tsv` - all tested terms per run
* `topGO/GO_BP_significant_all_runs.tsv` - reported terms of all runs, with DE gene IDs and Arabidopsis names
* `topGO/run_summary.csv`, `topGO/cross_source_agreement.csv`, `topGO/GO_BP_FDR05_terms_by_source_count.tsv`
* `topGO/gene_groups_identical_pattern.csv`

## Caveats

* Homology transfer: one Arabidopsis homolog per gene, no identity cut-off (as in the earlier analyses);
  several v4 genes can share one homolog or STRING protein, so tandem paralogs count more than once.
* Replicates A/B/C are the same three plants per genotype, sampled at every time point (see Methods), so the
  DE calls and hence GO terms describe these plants.
* Over-representation tests treat genes as independent; very small p-values should not be read literally.

## Paralog sensitivity (03)

Genes collapsed to annotation units (AGI for TAIR_GAF/STRING_Athal; STRING protein for STRING_Vitis); a unit is DE
if >= 1 of its genes is DE. Mean genes per unit: 1.73 (homolog routes; one AGI shared by 206 v4 genes) and 1.20
(STRING_Vitis). Gene-level FDR < 0.05 terms retained at unit level: TAIR_GAF 61.3%, STRING_Athal 62.8%,
STRING_Vitis 76.3% (`results/paralog_check/run_comparison.csv`, `term_retention.tsv`). Key terms (defense response,
response to other organism, cell wall organization, carbohydrate metabolism, light harvesting in PSI, DNA
replication, cell cycle) are retained in most runs.

## STRING API (04)

STRING v12.0 REST enrichment (`/api/json/enrichment`, species 29760) with the set's expressed genes as background
(`background_string_identifiers`), unit = STRING protein; STRING returns terms with FDR < 0.05 per category (GO,
KEGG, Reactome, Pfam, InterPro, SMART, keywords, COMPARTMENTS, network clusters). STRINGdb 2.24.3 is installed;
the REST endpoint it wraps is called directly to pass the custom background. Caveat: Reactome terms are projected
from human pathways (e.g. "Neutrophil degranulation") and are not interpretable for grapevine as named.

## KEGG (05)

KEGGREST + clusterProfiler::enricher (hypergeometric, BH, minGSSize 10, maxGSSize 500), routes `vvi` (v4 gene ->
STRING -> NCBI GeneID -> KEGG vvi; 20,935 genes) and `ath` (homolog AGI), at gene and unit level. KEGG link tables
snapshotted in `results/KEGG/kegg_snapshot_{vvi,ath}.tsv` (queried 2026-12-08). Overview maps flagged, not removed.

## GSEA (06) - ranked, threshold-free

fgsea 1.38 (fgseaMultilevel, minSize 15, maxSize 500, eps 0, seed 42) on all tested genes for the 18 contrasts
(groups I-VI: ORA only). Collections: GO BP (3 sources, propagated), KEGG vvi/ath, STRING Pfam. Rankings, both from
the batch-modelled DESeq2 fit on raw counts (~ batch + condition; ComBat not used):
* `results/GSEA/` - DESeq2 Wald z (rank-identical to sign(log2FC) x -log10(p), the metric of Reimand et al. 2019).
* `results/GSEA_lfc_fdr/` - sign(apeglm log2FC) x -log10(BH FDR) (`Rscript .../06_GSEA_fgsea.R 6 lfc_fdr`).
  NES agree (r = 0.88), but only 26% of Wald-significant sets stay FDR < 0.05 (60% of those with FDR < 0.001):
  FDR plateaus tie 17-30% of genes near 0. Report sets significant under both rankings.
Caveat: ribosome / RNA-processing / PPR sets shift strongly (e.g. Ribosome, Rpv12 vs susceptible 0 hpi, NES -3.15);
193 of 277 ribosomal genes have a significant batch coefficient (Wilcoxon vs other genes p = 5.5e-61) and the 0 hpi
resistant samples are all batch 1 -> not interpreted biologically.

## Robustness to one or two genes (07, 08)

* ORA: EASE-type jackknife (Hosack et al. 2003; Fisher p with 1 or 2 term DE genes removed, BH) + distinct homologs.
  62% of significant terms stay FDR < 0.05 after removing 2 genes AND have >= 3 distinct homologs/proteins;
  terms with 3-5 DE genes: 0% survive removal of 2 genes; > 50 DE genes: 89%.
* GSEA: removing the 1-2 leading-edge genes with largest |z|: sets with FDR < 0.001 100% retained, 0.001-0.01 81%,
  0.01-0.05 6%.
* `results/robustness/` tables + `Figure_term_robustness.{pdf,png}`.
