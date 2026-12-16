# Build (1) BED12 of the Ensembl_canonical transcript per gene (for RSeQC tin.py) and
# (2) GTF of all exons (for DegNorm, which merges exons per gene), restricted to the 26,169 analysed genes.
import sys, collections
gff, genelist, out = sys.argv[1], sys.argv[2], sys.argv[3]
keep = set(l.strip() for l in open(genelist) if l.strip())
tx = {}; exons = collections.defaultdict(list)
for l in open(gff):
    if l.startswith('#'): continue
    f = l.rstrip('\n').split('\t')
    if len(f) < 9: continue
    a = dict(x.split('=',1) for x in f[8].split(';') if '=' in x)
    if f[2] == 'mRNA':
        g = a['Parent'].replace('gene:','')
        if g in keep: tx[a['ID'].replace('transcript:','')] = (g, f[0], f[6], 'Ensembl_canonical' in a.get('tag',''))
    elif f[2] == 'exon':
        t = a['Parent'].replace('transcript:','')
        exons[t].append((int(f[3])-1, int(f[4])))
with open(out+'.canonical.bed12','w') as b, open(out+'.gtf','w') as g:
    for t,(gene,ch,st,can) in tx.items():
        ex = sorted(exons[t])
        if not ex: continue
        for s,e in ex:
            g.write(f'{ch}\tensembl\texon\t{s+1}\t{e}\t.\t{st}\t.\tgene_id "{gene}"; transcript_id "{t}";\n')
        if can:
            s0, e0 = ex[0][0], ex[-1][1]
            b.write('\t'.join(map(str,[ch,s0,e0,t,0,st,s0,e0,0,len(ex),','.join(str(e-s) for s,e in ex)+',',','.join(str(s-s0) for s,e in ex)+','])) + '\n')
print(len(tx), 'transcripts of', len(set(v[0] for v in tx.values())), 'genes;', sum(v[3] for v in tx.values()), 'canonical')
