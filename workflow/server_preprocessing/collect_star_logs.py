#!/usr/bin/env python3
"""Collect the STAR Log.final.out fields used by the batch and genotype tests.
Usage: python3 collect_star_logs.py --out mapping_statistics.tsv <sample>_Log.final.out [...]"""
import argparse, os, re

FIELDS = [('Number of input reads', 'input_reads'),
          ('Uniquely mapped reads number', 'uniquely_mapped'),
          ('Uniquely mapped reads %', 'uniquely_mapped_perc'),
          ('% of reads mapped to multiple loci', 'multimapped_perc'),
          ('% of reads mapped to too many loci', 'too_many_loci_perc'),
          ('% of reads unmapped: too many mismatches', 'unmapped_mismatches_perc'),
          ('% of reads unmapped: too short', 'unmapped_short_perc'),
          ('% of reads unmapped: other', 'unmapped_other_perc'),
          ('Mismatch rate per base, %', 'mismatch_rate_per_base')]

p = argparse.ArgumentParser()
p.add_argument('--out', required=True)
p.add_argument('logs', nargs='+')
a = p.parse_args()

rows = []
for f in a.logs:
    lib = re.sub(r'_Log\.final\.out$', '', os.path.basename(f))
    vals = {}
    for line in open(f):
        if '|' not in line:
            continue
        key, val = [x.strip() for x in line.split('|', 1)]
        for src, dst in FIELDS:
            if key == src:
                vals[dst] = val.rstrip('%')
    missing = [d for _, d in FIELDS if d not in vals]
    if missing:
        raise SystemExit(f'{f}: fields not found: {", ".join(missing)}')
    rows.append([lib] + [vals[d] for _, d in FIELDS])

with open(a.out, 'w') as out:
    out.write('library\t' + '\t'.join(d for _, d in FIELDS) + '\n')
    for r in sorted(rows):
        out.write('\t'.join(r) + '\n')
print(f'{len(rows)} libraries -> {a.out}')
