#!/usr/bin/env python3
"""Collect the per-library median TIN from the RSeQC tin.py summaries.
Usage: python3 collect_tin.py --tin-dir <TIN folder> --out TIN_median_per_library_36.csv"""
import argparse, csv, glob, os

p = argparse.ArgumentParser()
p.add_argument('--tin-dir', default='01_QC_and_Filtering/RNA_degradation/TIN')
p.add_argument('--out', required=True)
a = p.parse_args()

rows = []
for f in sorted(glob.glob(os.path.join(a.tin_dir, '*', '*.summary.txt'))):
    lib = os.path.basename(os.path.dirname(f))
    r = list(csv.DictReader(open(f), delimiter='\t'))
    if len(r) != 1:
        raise SystemExit(f'{f}: expected one summary row, found {len(r)}')
    rows.append((lib, r[0]['TIN(median)'], r[0]['TIN(mean)'], r[0]['TIN(stdev)']))

with open(a.out, 'w') as out:
    out.write('library,TIN_median,TIN_mean,TIN_sd\n')
    for r in rows:
        out.write(','.join(r) + '\n')
print(f'{len(rows)} libraries -> {a.out}')
