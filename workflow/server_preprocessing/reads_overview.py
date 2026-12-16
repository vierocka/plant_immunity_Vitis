#!/usr/bin/env python3
"""Build reads_overview.csv: the four Trimmomatic read-retention metrics per library.
Usage: python3 reads_overview.py --out reads_overview.csv <sample>_summary.txt [...]"""
import argparse, os

KEYS = {'Input Read Pairs': 'input_pairs', 'Both Surviving Read Percent': 'both_ok_Perc',
        'Forward Only Surviving Read Percent': 'Forw_ok_perc',
        'Reverse Only Surviving Read Percent': 'Reverse_ok_perc', 'Dropped Read Percent': 'dropped_perc'}
COLS = ['input_pairs', 'both_ok_Perc', 'Forw_ok_perc', 'Reverse_ok_perc', 'dropped_perc']

p = argparse.ArgumentParser()
p.add_argument('--out', required=True)
p.add_argument('summaries', nargs='+')
a = p.parse_args()

rows = []
for f in a.summaries:
    lib = os.path.basename(f).replace('_summary.txt', '')
    vals = {}
    for line in open(f):
        if ':' not in line:
            continue
        key, val = [x.strip() for x in line.split(':', 1)]
        if key in KEYS:
            vals[KEYS[key]] = val
    missing = [c for c in COLS if c not in vals]
    if missing:
        raise SystemExit(f'{f}: fields not found: {", ".join(missing)}')
    rows.append([lib] + [vals[c] for c in COLS])

with open(a.out, 'w') as out:
    out.write('ID\t' + '\t'.join(COLS) + '\n')
    for r in sorted(rows):
        out.write('\t'.join(r) + '\n')
print(f'{len(rows)} libraries -> {a.out}')
