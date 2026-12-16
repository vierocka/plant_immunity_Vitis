#!/usr/bin/env python3
"""08_GO_enrichment / 11_build_AdditionalFile_GO.py  (2026-12-11)
Additional file [GO] (Table S[GO]) of the BMC revision: GSEA (fgsea) results of 06_GSEA_fgsea.R for the 18 DESeq2 contrasts.
Rows = gene sets with FDR < 0.05 under the primary (Wald) ranking; the sensitivity ranking (sign(log2FC) x -log10(FDR)) is
joined from results/GSEA_lfc_fdr/GSEA_all.tsv.gz. Sheets: README, GSEA_GO (3 GO sources), GSEA_KEGG (vvi, ath),
Batch_association and Batch_vs_NES_correlation (2026-12-14, VK; from 13_batch_association_all_sets.R).
Run from plant_immunity_Vitis/:  python3 08_GO_enrichment/scripts/11_build_AdditionalFile_GO.py <out.xlsx>"""
import sys, re
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font
from openpyxl.utils import get_column_letter

OUT = sys.argv[1]
R = '08_GO_enrichment/results/'
key = ['family', 'contrast', 'collection', 'pathway']
w = pd.read_csv(R + 'GSEA/GSEA_FDR05.tsv', sep='\t')
l = pd.read_csv(R + 'GSEA_lfc_fdr/GSEA_all.tsv.gz', sep='\t')[key + ['NES', 'padj']].rename(columns={'NES': 'NES_lfcFDR', 'padj': 'FDR_lfcFDR'})
assert (w['padj'] < 0.05).all() and not l.duplicated(key).any()
d = w.merge(l, on=key, how='left').rename(columns={'NES': 'NES_Wald', 'padj': 'FDR_Wald', 'pval': 'P_Wald', 'size': 'set_size'})
d['FDR05_both_rankings_same_direction'] = (d['FDR_lfcFDR'] < 0.05) & (pd.Series(d['NES_Wald']).apply(lambda x: x > 0) == (d['NES_lfcFDR'] > 0))
go = d[d['collection'].str.startswith('GO_')].copy()
both = go[go['FDR05_both_rankings_same_direction']].assign(sign=lambda x: x['NES_Wald'] > 0)
nsrc = both.groupby(['family', 'contrast', 'pathway', 'sign'])['collection'].nunique().rename('n_GO_sources_both_rankings').reset_index()
go = go.assign(sign=go['NES_Wald'] > 0).merge(nsrc, on=['family', 'contrast', 'pathway', 'sign'], how='left').drop(columns='sign')
go['n_GO_sources_both_rankings'] = go['n_GO_sources_both_rankings'].fillna(0).astype(int)
kegg = d[d['collection'].str.startswith('KEGG_')].copy()
ba = pd.read_csv(R + 'batch_association/set_batch_association.tsv', sep='\t')
bc = pd.read_csv(R + 'batch_association/batch_vs_NES_correlation.csv')
bflag = ba[['collection', 'set_ID', 'batch_associated']].rename(columns={'set_ID': 'pathway'})
go = go.merge(bflag, on=['collection', 'pathway'], how='left'); kegg = kegg.merge(bflag, on=['collection', 'pathway'], how='left')
assert go['batch_associated'].notna().all() and kegg['batch_associated'].notna().all()
for x in (go, kegg):
    x['ribosome_related_not_interpreted'] = x['term'].str.contains('ribosom', case=False, na=False)
    x['higher_in'] = [c.split('_vs_')[0] if n > 0 else re.sub(r'_\d+hpi$', '', c.split('_vs_')[1]) for c, n in zip(x['contrast'], x['NES_Wald'])]
    x['contrast_type'] = x['family'].map({'vsSusc': 'resistant vs susceptible', 'RvsR': 'between resistant genotypes'})
    x['contrast'] = x['contrast'].str.replace('Susc', 'susceptible')
cols_go = ['contrast_type', 'contrast', 'collection', 'pathway', 'term', 'set_size', 'NES_Wald', 'P_Wald', 'FDR_Wald', 'NES_lfcFDR', 'FDR_lfcFDR',
           'FDR05_both_rankings_same_direction', 'n_GO_sources_both_rankings', 'higher_in', 'ribosome_related_not_interpreted', 'batch_associated',
           'leadingEdge_n', 'leadingEdge']
cols_kegg = [c for c in cols_go if c != 'n_GO_sources_both_rankings']
go = go.sort_values(['contrast_type', 'contrast', 'collection', 'FDR_Wald'], ascending=[False, True, True, True])[cols_go]
kegg = kegg.sort_values(['contrast_type', 'contrast', 'collection', 'FDR_Wald'], ascending=[False, True, True, True])[cols_kegg]
for x in (go, kegg): x.rename(columns={'pathway': 'set_ID', 'term': 'set_name'}, inplace=True)

readme = [
    ('Additional file [GO]: Table S[GO]. Gene set enrichment analysis (GO biological processes and KEGG pathways) of all contrasts.', ''),
    ('', ''),
    ('Method', 'For each of the 18 DESeq2 contrasts (9 resistant genotype vs susceptible control: Rpv12, Rpv12+1, Rpv12+1+3 at 0, 6 and 24 hpi; '
               '9 between resistant genotypes), all tested genes were ranked by the DESeq2 Wald statistic (design ~ batch + condition, raw counts) '
               'and tested with fgsea 1.38 (fgseaMultilevel; set size 15-500; eps = 0; seed 42). BH-adjusted P values (FDR) within each contrast '
               'and collection. Sensitivity ranking: sign(apeglm log2FC) x -log10(FDR) from the same DESeq2 fit.'),
    ('Collections', 'GO_TAIR: GO biological processes of the closest Arabidopsis homolog (TAIR GAF); GO_STRING_Athal and GO_STRING_Vitis: STRING v12 '
                    'Arabidopsis and grapevine GO annotations; all GO maps propagated to parent terms (GO.db). KEGG_vvi and KEGG_ath: KEGG pathways '
                    '(grapevine genes via STRING aliases; Arabidopsis homologs).'),
    ('Rows', 'Sets with FDR < 0.05 under the Wald ranking. Sets reported in the main text met FDR < 0.05 with the same direction under both '
             'rankings (column FDR05_both_rankings_same_direction); for GO terms, n_GO_sources_both_rankings gives the agreement across the three '
             'annotation sources.'),
    ('', ''),
    ('Column', 'Definition'),
    ('contrast_type', 'resistant vs susceptible, or between resistant genotypes'),
    ('contrast', 'A_vs_B_<time>: positive NES = higher transcript levels of the set genes in A than in B'),
    ('collection', 'gene set collection (see above)'),
    ('set_ID / set_name', 'GO identifier or KEGG pathway identifier, and name'),
    ('set_size', 'number of ranked genes in the set'),
    ('NES_Wald, P_Wald, FDR_Wald', 'normalized enrichment score, P value and BH-adjusted P value, Wald ranking (primary)'),
    ('NES_lfcFDR, FDR_lfcFDR', 'the same under the sign(log2FC) x -log10(FDR) ranking (sensitivity)'),
    ('FDR05_both_rankings_same_direction', 'TRUE if FDR < 0.05 under both rankings with the same sign of NES'),
    ('n_GO_sources_both_rankings', 'number of GO sources (0-3) in which the term met FDR05_both_rankings_same_direction for this contrast and direction'),
    ('higher_in', 'genotype in which the set genes had higher transcript levels'),
    ('ribosome_related_not_interpreted', 'TRUE for ribosome-related sets, not interpreted: 193 of 273 ribosomal genes (71%) had a significant batch term '
                                         '(DESeq2 likelihood-ratio test, FDR < 0.05), compared with 51% of the other genes'),
    ('batch_associated', 'TRUE if the set is batch-associated (sheet Batch_association)'),
    ('leadingEdge_n, leadingEdge', 'number and identifiers (with Arabidopsis homolog symbol where available) of the leading-edge genes, Wald ranking'),
]
readme += [
    ('', ''),
    ('Sheet Batch_association', 'All gene sets tested above (GO: 3 sources; KEGG: vvi, ath). Gene-wise sequencing-batch statistic: DESeq2 '
     'likelihood-ratio test of the batch term (~ batch + condition vs ~ condition). For each set, the batch statistics of its genes were '
     'compared with those of all other genes (one-sided Wilcoxon rank-sum test; BH within collection).'),
    ('n_genes_tested', 'set genes with a batch test'),
    ('n_batch_FDR05, frac_batch_set, frac_batch_other', 'set genes with batch FDR < 0.05, and the fraction among set genes and among all other genes'),
    ('batch_AUC', 'probability that a set gene has a larger batch statistic than another gene (0.5 = no association)'),
    ('batch_P, batch_FDR, batch_associated', 'one-sided Wilcoxon P (set > other genes), BH-adjusted within collection, and TRUE if batch_FDR < 0.05'),
    ('Sheet Batch_vs_NES_correlation', 'For each contrast and collection, Spearman correlation across the tested sets between batch_AUC and the NES '
     '(Wald ranking), and between batch_AUC and |NES|, with P and BH-adjusted P across all rows. Gene sets overlap (GO hierarchy), so the P '
     'values treat sets as independent and are optimistic.'),
]
wb = Workbook(); ws = wb.active; ws.title = 'README'
for a, b in readme: ws.append([a, b])
ws['A1'].font = Font(bold=True); ws['A7'].font = Font(bold=True); ws['B7'].font = Font(bold=True)
ws.column_dimensions['A'].width = 36; ws.column_dimensions['B'].width = 140
ba = ba.sort_values(['collection', 'batch_FDR'])
bc = bc.rename(columns={'family': 'contrast_type'}).assign(contrast_type=lambda x: x['contrast_type'].map(
    {'vsSusc': 'resistant vs susceptible', 'RvsR': 'between resistant genotypes'}), contrast=lambda x: x['contrast'].str.replace('Susc', 'susceptible'))
for name, x in (('GSEA_GO', go), ('GSEA_KEGG', kegg), ('Batch_association', ba), ('Batch_vs_NES_correlation', bc)):
    s = wb.create_sheet(name); s.append(list(x.columns))
    for c in s[1]: c.font = Font(bold=True)
    for row in x.itertuples(index=False): s.append(list(row))
    s.freeze_panes = 'A2'
    for i, c in enumerate(x.columns, 1): s.column_dimensions[get_column_letter(i)].width = 14 if c != 'set_name' else 45
wb.save(OUT)
print('GO rows', len(go), 'both rankings', int(go['FDR05_both_rankings_same_direction'].sum()), '| KEGG rows', len(kegg),
      'both', int(kegg['FDR05_both_rankings_same_direction'].sum()), '| contrasts', go['contrast'].nunique())
