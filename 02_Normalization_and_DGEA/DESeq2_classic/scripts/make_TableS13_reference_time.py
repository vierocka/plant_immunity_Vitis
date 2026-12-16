"""Additional file [RT] (Table S[RT]; final number assigned in the renumbering pass): persistence of the 0 hpi differences against later susceptible-control references.
Input: results/DGEA_reanalysis/reference_time_retention_summary.csv and _gene_level.csv.gz (reference_time_retention.R).
Usage: python3 make_TableS13_reference_time.py <n_DEGs_susceptible_6_vs_0> <output.xlsx>"""
import csv, gzip, os, sys
from collections import defaultdict
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment

N_S6 = int(sys.argv[1]); OUT = sys.argv[2]
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, 'results', 'DGEA_reanalysis') + os.sep
summ = list(csv.DictReader(open(R + 'reference_time_retention_summary.csv')))
assert len(summ) == 6

notes = [
    'Table S[RT]. Persistence of the differences at 0 hpi when the susceptible control at 6 or 24 hpi is the reference.',
    'Each resistant genotype at 0 hpi was compared with the susceptible control at 0, 6 and 24 hpi (DESeq2 on raw counts of all 36 libraries, 26,169 genes, '
    'design ~ batch + condition, one fitted model; apeglm log2 fold changes; DE = Benjamini-Hochberg FDR < 0.05 and |log2FC| > 1). The resistant libraries are the same in all three comparisons; only the susceptible reference changes.',
    'Direction: higher or lower transcript level in the resistant genotype than in the susceptible control at 0 hpi. DEGs vs 0 / 6 / 24 hpi: number of DEGs in that direction against each reference.',
    f'Still DE vs 6 hpi (%): of the genes DE against the 0 hpi reference, the percentage that were also DE in the same direction against the 6 hpi reference. The susceptible control differed between 0 and 6 hpi in {N_S6} genes, '
    'so this percentage shows how many calls persist when the reference libraries change but the reference condition barely differs (replicate variation and the DE threshold); it is the baseline for the 24 hpi value.',
    'Still DE vs 24 hpi (%): the same percentage against the 24 hpi reference. A value below the 6 hpi baseline means that more of the 0 hpi differences were no longer called against the susceptible control at 24 hpi.',
    'Lost at 24 hpi only / lost at 6 hpi only: genes of the 0 hpi set no longer DE against one of the two later references but still DE against the other (discordant pairs). '
    'P: McNemar test with continuity correction on these discordant pairs; FDR: Benjamini-Hochberg across the six tests.',
    'Jaccard 0-6 / 0-24: overlap between the DE sets against the 0 hpi and the 6 or 24 hpi reference. New vs 24 hpi: genes DE against the 24 hpi but not against the 0 hpi reference.',
    'Caveat: the susceptible libraries at 0 and 24 hpi were sequenced in different batch compositions (0 hpi: B2, B1, B2; 24 hpi: B2, B2, B1); batch is a model covariate, but with three libraries per condition time since inoculation, batch and the state of the sampled plants cannot be fully separated.',
    'Sheets Rpv12, Rpv12+1, Rpv12+1+3: gene-level results for all genes DE against at least one of the three references (log2FC positive = higher in the resistant genotype at 0 hpi).',
    'Script: plant_immunity_Vitis/02_Normalization_and_DGEA/DESeq2_classic/scripts/reference_time_retention.R',
]
head = ['Genotype at 0 hpi', 'Direction', 'DEGs vs 0 hpi', 'DEGs vs 6 hpi', 'DEGs vs 24 hpi', 'Still DE vs 6 hpi (%)', 'Still DE vs 24 hpi (%)',
        'Lost at 24 hpi only', 'Lost at 6 hpi only', 'P (McNemar)', 'FDR', 'Jaccard 0-6', 'Jaccard 0-24', 'New vs 24 hpi']
wb = Workbook(); ws = wb.active; ws.title = 'summary'
for n in notes:
    ws.append([n]); ws.cell(ws.max_row, 1).alignment = Alignment(wrap_text=False)
ws.cell(1, 1).font = Font(bold=True)
ws.append([]); ws.append(head)
for c in ws[ws.max_row]: c.font = Font(bold=True)
for s in summ:
    ws.append([s['genotype_0hpi'], s['direction'], int(s['n_vs_susc_0']), int(s['n_vs_susc_6']), int(s['n_vs_susc_24']),
               round(100 * float(s['retained_at_6']), 1), round(100 * float(s['retained_at_24']), 1),
               int(s['lost_at_24_only']), int(s['lost_at_6_only']), float('%.3g' % float(s['p_mcnemar'])), float('%.3g' % float(s['fdr_bh'])),
               float(s['jaccard_0_6']), float(s['jaccard_0_24']), int(s['new_at_24_not_at_0'])])
for col, w in zip('ABCDEFGHIJKLMN', [16, 20, 13, 13, 14, 19, 20, 17, 16, 12, 10, 11, 12, 13]): ws.column_dimensions[col].width = w

g = defaultdict(dict)
with gzip.open(R + 'reference_time_retention_gene_level.csv.gz', 'rt') as f:
    for r in csv.DictReader(f):
        g[r['genotype_0hpi']].setdefault(r['gene'], {})[r['susceptible_hpi']] = r

def call(r):
    if r is None or r['padj_zero_null'] == 'NA' or r['DE_primary'] != 'TRUE': return ''
    return 'higher' if float(r['log2FC_apeglm']) > 0 else 'lower'

for geno in ['Rpv12', 'Rpv12+1', 'Rpv12+1+3']:
    w = wb.create_sheet(geno)
    w.append([f'{geno} at 0 hpi vs susceptible control at 0, 6 and 24 hpi; genes DE against at least one reference. Call: higher/lower in {geno}; empty = not DE (NA FDR = filtered by DESeq2 independent filtering).'])
    w.append(['gene'] + [f'{k} vs susceptible {t} hpi' for t in ('0', '6', '24') for k in ('log2FC', 'FDR', 'call')] + ['0 hpi set: still DE vs 6 hpi', '0 hpi set: still DE vs 24 hpi'])
    for c in w[2]: c.font = Font(bold=True)
    n = 0
    for gene, d in sorted(g[geno].items()):
        calls = {t: call(d.get(t)) for t in ('0', '6', '24')}
        if not any(calls.values()): continue
        row = [gene]
        for t in ('0', '6', '24'):
            r = d.get(t)
            row += [round(float(r['log2FC_apeglm']), 3) if r and r['log2FC_apeglm'] != 'NA' else None,
                    float('%.3g' % float(r['padj_zero_null'])) if r and r['padj_zero_null'] != 'NA' else 'NA', calls[t]]
        row += [('yes' if calls['6'] == calls['0'] else 'no') if calls['0'] else '', ('yes' if calls['24'] == calls['0'] else 'no') if calls['0'] else '']
        w.append(row); n += 1
    w.column_dimensions['A'].width = 16
    # cross-check against the summary
    for s in summ:
        if s['genotype_0hpi'] != geno: continue
        lab = 'higher' if s['direction'].startswith('higher') else 'lower'
        s0 = [d for d in g[geno].values() if call(d.get('0')) == lab]
        r6 = sum(call(d.get('6')) == lab for d in s0) / len(s0); r24 = sum(call(d.get('24')) == lab for d in s0) / len(s0)
        assert len(s0) == int(s['n_vs_susc_0']) and abs(r6 - float(s['retained_at_6'])) < 6e-4 and abs(r24 - float(s['retained_at_24'])) < 6e-4, (geno, lab)
    print(geno, 'gene rows', n)
wb.save(OUT); print('saved', OUT)
