"""Offline test of chain filters on the chain dump of setting ab (09-dump-chains.sh), before any impg code.
Chain labels. yeast: homolog = overlaps the minimap2 truth interval of its region and haplotype; copy = else overlaps a gene copy of
06-yeast-copies.sh; false = the rest. human: homolog = overlaps the PAF interval; copy = else overlaps a PARALOG hit of 04-offtarget-align.sh; false = the rest.
Locus = chains of one region and contig (any strand) with target gaps <= 10 kb; loc_cov = query bp their syncmers cover (summed, at most the
query length); rel = loc_cov / the largest loc_cov of the haplotype. low<c> = share of syncmers with at most c copies per haplotype is read from
the occurrence quantiles (occurrences / 2N). Per filter: share of chains kept per label and pairs (region, haplotype) that lose every homolog chain.
GAP = the locus gap in bp (default 10000), or q = min(30000, max(query length, 1000)), or 0. Usage: python3 -I 10-chain-filters.py yeast|human W S CH OUT [GAP]"""
import sys, gzip, glob
import numpy as np
from collections import defaultdict as D
which, W, S, CH, out = sys.argv[1:6]
GAP = sys.argv[6] if len(sys.argv) > 6 else '10000'
hap = lambda c: "#".join(c.split("#")[:2])
def union(v):
    o = []
    for a, b in sorted(v):
        if o and a <= o[-1][1]: o[-1][1] = max(o[-1][1], b)
        else: o.append([a, b])
    return o
hit = lambda v, a, b: any(x < b and a < y for x, y in v)
T, C, reg, half, strat = D(list), D(list), {}, {}, {}
if which == "yeast":
    REF, N = "S288C#0", 48
    hdr, *rows = [l.rstrip("\n").split("\t") for l in open(f"{S}/regions/regions.tsv")]
    for r in rows: reg.setdefault((r[4], int(r[5]), int(r[6])), r[0]); half[r[0]] = r[3]; strat[r[0]] = r[2]
    for l in open(f"{S}/regions/truth.tsv"):
        f = l.rstrip("\n").split("\t")
        if f[0] != "name" and f[-1] != "-":
            for x in f[-1].split(","):
                c, ab = x.rsplit(":", 1); a, b = ab.split("-"); T[(f[0], c)].append((int(a), int(b)))
    nm = dict(l.rstrip("\n").split("\t") for l in open(f"{W}/yeast/copies/genes.tsv"))
    for p in glob.glob(f"{W}/yeast/copies/*.paf"):
        for l in open(p):
            x = l.split("\t")
            if int(x[9]) / int(x[10]) >= .9 and (int(x[3]) - int(x[2])) / int(x[1]) >= .5: C[(nm[x[0]], x[5])].append((int(x[7]), int(x[8])))
else:
    REF, N = "grch38#1", 78
    for l in list(open(f"{CH}/regions/regions.tsv"))[1:]:
        r = l.rstrip("\n").split("\t"); reg[("grch38#1#" + r[1], int(r[2]), int(r[3]))] = r[0]; half[r[0]] = "human"; strat[r[0]] = r[4]
    for l in open(f"{CH}/runs/paf/q.bed"):
        c, a, b, n = l.split("\t")[:4]; T[(n, c)].append((int(a), int(b)))
    sys.path.insert(0, f"{W}/scripts")
    from split05 import paralogs
    for k, v in paralogs(f"{W}/human", CH).items(): C[k] = v
T = {k: union(v) for k, v in T.items()}; C = {k: union(v) for k, v in C.items()}
X, key, ctg = [], [], []
for l in gzip.open(f"{W}/dump/{which}.tsv.gz", "rt"):
    f = l.split("\t")
    if hap(f[4]) == REF: continue
    n = reg[(f[1], int(f[2]), int(f[3]))]; a, b = int(f[6]), int(f[7]); k = (n, f[4])
    lab = 0 if hit(T.get(k, ()), a, b) else 1 if hit(C.get(k, ()), a, b) else 2
    X.append((lab, a, b, int(f[3]) - int(f[2]), int(f[8]), int(f[10]) - int(f[9]), int(f[11]), *(int(x) / (2 * N) for x in f[12:17]))); key.append((n, hap(f[4]))); ctg.append(k)
X = np.array(X, float); lab, a, b, ql, nq, span, cov, o0, o10, o25, o50, o100 = X.T
gap = np.clip(ql, 1000, 30000) if GAP == 'q' else np.full(len(X), float(GAP))
loc = np.zeros(len(X)); order = sorted(range(len(X)), key=lambda i: (ctg[i], a[i])); i = 0
while i < len(order):
    j, e, s = i, b[order[i]], cov[order[i]]
    while j + 1 < len(order) and ctg[order[j + 1]] == ctg[order[i]] and a[order[j + 1]] <= e + gap[order[j]]: j += 1; e = max(e, b[order[j]]); s += cov[order[j]]
    for x in order[i:j + 1]: loc[x] = min(s, ql[x])
    i = j + 1
best = D(float)
for k, v in zip(key, loc): best[k] = max(best[k], v)
rel = np.array([v / best[k] for k, v in zip(key, loc)])
F = {"all": np.ones(len(X), bool)}
for t in (.05, .1, .15, .2, .25, .3, .5): F[f"rel{t}"] = rel >= t
for t in (.02, .05, .1, .2): F[f"loccov{t}"] = loc >= t * ql
for c in (1.5, 2, 3, 5): F[f"min{c}"] = o0 <= c; F[f"q25_{c}"] = o25 <= c; F[f"med{c}"] = o50 <= c
for t in (.1, .15, .2, .3):
    for c in (1.5, 2, 3): F[f"rel{t}|min{c}"] = (rel >= t) | (o0 <= c); F[f"rel{t}|med{c}"] = (rel >= t) | (o50 <= c)
for m in (4, 5, 6, 8, 10): F[f"nq{m}"] = nq >= m; F[f"nq{m}|rel.2"] = (nq >= m) | (rel >= .2)
with open(out, "w") as o:
    o.write("half\tstratum\tfilter\thomolog_chains\tkept\tcopy_chains\tkept\tfalse_chains\tkept\tpairs_with_homolog\tpairs_lost\n")
    H = np.array([half[k[0]] for k in key]); G = np.array([strat[k[0]] for k in key]); K = np.array([hash(k) for k in key])
    for h in sorted(set(H)):
        for g in ["all"] + sorted(set(G)):
            s = (H == h) & ((G == g) | (g == "all"))
            P = set(K[s & (lab == 0)])
            for f, m in F.items():
                r = [h, g, f]
                for c in (0, 1, 2): t = s & (lab == c); r += [t.sum(), f"{(t & m).sum() / max(t.sum(), 1):.4f}"]
                o.write("\t".join(map(str, r + [len(P), len(P - set(K[s & m & (lab == 0)]))])) + "\n")
