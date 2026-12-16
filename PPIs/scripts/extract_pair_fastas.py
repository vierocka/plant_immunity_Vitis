#!/usr/bin/env python3
"""Write one two-sequence FASTA per gene pair, for a ColabFold batch run.
Usage: python3 PPIs/scripts/extract_pair_fastas.py --proteome <pep.fa> --pairs <pairs.tsv> --outdir <dir>"""
import argparse, csv, os

p = argparse.ArgumentParser()
p.add_argument('--proteome', required=True)
p.add_argument('--pairs', required=True)
p.add_argument('--outdir', required=True)
a = p.parse_args()

# one protein sequence per gene model, keyed by the gene id in the header
seq, gene = {}, None
for line in open(a.proteome):
    if line.startswith('>'):
        gene = line[1:].split()[0].split('.')[0]
        seq[gene] = []
    elif gene:
        seq[gene].append(line.strip())
seq = {g: ''.join(s) for g, s in seq.items()}

os.makedirs(a.outdir, exist_ok=True)
n = 0
for r in csv.DictReader(open(a.pairs), delimiter='\t'):
    a_id, b_id = r['gene_a'], r['gene_b']
    missing = [g for g in (a_id, b_id) if g not in seq]
    if missing:
        raise SystemExit(f'not in the proteome: {", ".join(missing)}')
    with open(os.path.join(a.outdir, f'{a_id}__{b_id}.fa'), 'w') as out:
        out.write(f'>{a_id}\n{seq[a_id]}\n>{b_id}\n{seq[b_id]}\n')
    n += 1
print(f'{n} pair FASTA files -> {a.outdir}')
