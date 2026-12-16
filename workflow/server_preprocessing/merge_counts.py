#!/usr/bin/env python3
"""Merge featureCounts outputs into the count matrix, dropping low-count features.
Usage: python3 merge_counts.py --cutoff 15 --out RawCounts.csv <sample>.count [...]"""
import argparse, os

p = argparse.ArgumentParser()
p.add_argument('--cutoff', type=int, default=15)
p.add_argument('--out', required=True)
p.add_argument('counts', nargs='+')
a = p.parse_args()

matrix, genes, names = {}, [], []
for f in a.counts:
    name = os.path.basename(f).split('.')[0]
    names.append(name)
    col = {}
    with open(f) as fh:
        for line in fh:
            if line.startswith('#') or line.startswith('Geneid'):
                continue
            parts = line.rstrip('\n').split('\t')
            col[parts[0]] = int(parts[-1])
    if not genes:
        genes = list(col)
    elif list(col) != genes:
        raise SystemExit(f'{f}: feature order differs from the first file')
    matrix[name] = col

kept = [g for g in genes if sum(matrix[n][g] for n in names) >= a.cutoff]
with open(a.out, 'w') as out:
    out.write('geneID\t' + '\t'.join(names) + '\n')
    for g in kept:
        out.write(g + '\t' + '\t'.join(str(matrix[n][g]) for n in names) + '\n')
print(f'{len(kept)} of {len(genes)} features kept (total >= {a.cutoff}) for {len(names)} libraries -> {a.out}')
