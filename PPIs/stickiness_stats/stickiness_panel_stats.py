"""R1.14 (BMC revision 2026-12-09): statistics on the 100-protein stickiness panel (Table S10 sheet promiscuity_stickiness_tests_al).
Each pair = 5 AF2-Multimer models (one seed); strict PASS = all 5 models ipTM>=0.75 & >=5 contacts & mean contact PAE<10 A.
Outputs per-query strict pass rate (pairs with 5/5 model coverage), Clopper-Pearson 95% CI, and a permutation test
(10,000 shuffles of query labels over pairs) for whether a query's pass count is lower than expected from the panel-wide rate."""
import openpyxl, collections, random, sys
from scipy.stats import beta, fisher_exact
f = "draft/Sections_by_VK/BMC_PlantBiology/Supplementary_tables/Additional_file_18_TableS10.xlsx"
ws = openpyxl.load_workbook(f, read_only=True)["promiscuity_stickiness_tests_al"]
rows = list(ws.iter_rows(values_only=True)); hdr = rows[4]; ix = {h: i for i, h in enumerate(hdr)}
pairs = {}
for r in rows[5:]:
    if r[0] is None or r[ix['geneB_gene_id']] is None or not str(r[0]).startswith('Vitvi'): continue
    key = (r[ix['geneA_gene_id']], r[ix['geneB_gene_id']])
    pairs[key] = (r[ix['n_models_found']], r[ix['Strict_5model_verdict']], r[ix['geneB_common_name']], r[ix['geneA_common_name']])
# identify the query side: the gene that occurs in ~100 pairs
cnt = collections.Counter([a for a, b in pairs] + [b for a, b in pairs])
queries = [g for g, n in cnt.items() if n >= 50]
print("pairs parsed:", len(pairs), "queries:", len(queries))
data = []  # (query, pass)
qname = {}
for (a, b), (nf, v, nb, na) in pairs.items():
    q = a if a in queries else b
    qname[q] = qname.get(q) or (na if q == a else nb)
    if nf == 5 or str(nf) == '5': data.append((q, v == 'PASS'))
tot = len(data); tp = sum(p for _, p in data); print(f"pairs with 5/5 coverage: {tot}; strict PASS: {tp} ({100*tp/tot:.2f}%)")
def cp(k, n): return (0 if k == 0 else beta.ppf(0.025, k, n-k+1), 1 if k == n else beta.ppf(0.975, k+1, n-k))
random.seed(1); labs = [q for q, _ in data]; pas = [p for _, p in data]
obs = collections.Counter(q for q, p in data if p); nq = collections.Counter(labs)
perm_le = collections.Counter(); perm_ge = collections.Counter(); B = 10000
for _ in range(B):
    random.shuffle(pas); c = collections.Counter(q for q, p in zip(labs, pas) if p)
    for q in nq:
        perm_le[q] += c[q] <= obs[q]; perm_ge[q] += c[q] >= obs[q]
out = ["query\tname\tn_pairs_5of5\tstrict_pass\tpct\tCI95_low\tCI95_high\tp_perm_fewer_or_equal\tp_perm_more_or_equal"]
for q in sorted(nq, key=lambda q: -obs[q] / nq[q]):
    lo, hi = cp(obs[q], nq[q])
    out.append(f"{q}\t{qname[q]}\t{nq[q]}\t{obs[q]}\t{100*obs[q]/nq[q]:.1f}\t{100*lo:.1f}\t{100*hi:.1f}\t{(perm_le[q]+1)/(B+1):.4f}\t{(perm_ge[q]+1)/(B+1):.4f}")
open("plant_immunity_Vitis/PPIs/stickiness_stats/stickiness_per_query.tsv", "w").write("\n".join(out) + "\n")
print("\n".join(out))
