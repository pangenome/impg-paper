"""Spanning recall, copies of multi-copy genes and output outside the truth intervals by region length, 42 S. cerevisiae haplotypes, both halves.
Copy rule as 08-yeast-copies.py. Usage: python3 -I 21-by-length.py YEAST_DIR S SPECIES OUT SETTING..."""
import sys, glob
from collections import defaultdict as D
Y, S, species, out, *settings = sys.argv[1:]
hap = lambda c: "#".join(c.split("#")[:2])
cer = {f[0] for f in (l.rstrip("\n").split("\t") for l in open(species)) if f[1] == "Saccharomyces cerevisiae" and f[0] != "S288C#0"}
assert len(cer) == 42, len(cer)
size = {n: int(b) - int(a) for c, a, b, n in (l.split()[:4] for l in open(f"{S}/regions/regions.bed"))}
BINS = [(1000, "<1 kb"), (2000, "1-2 kb"), (5000, "2-5 kb"), (10000, "5-10 kb"), (1 << 40, ">=10 kb")]
lb = {n: next(x for m, x in BINS if z < m) for n, z in size.items()}
def union(v):
    o = []
    for a, b in sorted(v):
        if o and a <= o[-1][1]: o[-1][1] = max(o[-1][1], b)
        else: o.append([a, b])
    return o
cov = lambda u, a, b: sum(max(0, min(b, y) - max(a, x)) for x, y in u)
truth, tiv = {}, {}
for l in open(f"{S}/regions/truth.tsv"):
    f = l.rstrip("\n").split("\t")
    if f[0] == "name" or f[1] not in cer: continue
    truth[f[0], f[1]] = f[2] == "1"; d = D(list)
    for x in f[-1].split(",") if f[-1] != "-" else []:
        c, ab = x.rsplit(":", 1); a, b = ab.split("-"); d[c].append((int(a), int(b)))
    tiv[f[0], f[1]] = {c: union(v) for c, v in d.items()}
name = dict(l.rstrip("\n").split("\t") for l in open(f"{Y}/copies/genes.tsv")); cop = D(lambda: D(list))
for p in glob.glob(f"{Y}/copies/*.paf"):
    for l in open(p):
        x = l.split("\t")
        if hap(x[5]) in cer and int(x[9]) / int(x[10]) >= 0.9 and (int(x[3]) - int(x[2])) / int(x[1]) >= 0.5:
            cop[name[x[0]], hap(x[5])][x[5]].append((int(x[7]), int(x[8])))
cop = {k: {c: union(v) for c, v in d.items()} for k, d in cop.items()}
cop = {k: d for k, d in cop.items() if sum(map(len, d.values())) >= 2}
with open(out, "w") as o:
    o.write("setting\tlength\tregions\ttruth_span\tfound\trecall\tcopies\tcopies_found\tcopy_recall\toutside_truth_mb\n")
    for s in settings:
        sup = {(f[3], hap(f[0])) for f in (l.rstrip("\n").split("\t") for l in open(f"{Y}/runs/{s}/r0.sup"))}
        iv = D(lambda: D(list))
        for l in open(f"{Y}/runs/{s}/q.bed"):
            c, a, b, n = l.rstrip("\n").split("\t")[:4]
            if hap(c) in cer: iv[n, hap(c)][c].append((int(a), int(b)))
        A = D(lambda: [0] * 5)
        for k, t in truth.items():
            r = A[lb[k[0]]]; r[0] += t; r[1] += t and k in sup
            for c, v in iv.get(k, {}).items():
                u = union(v); r[4] += sum(b - a for a, b in u) - sum(cov(tiv[k].get(c, []), a, b) for a, b in u)
        for k, d in cop.items():
            r = A[lb[k[0]]]
            for c, v in d.items():
                u = union(iv.get(k, {}).get(c, []))
                for a, b in v: r[2] += 1; r[3] += cov(u, a, b) >= 0.5 * (b - a)
        for _, x in BINS:
            r = A[x]; o.write(f"{s}\t{x}\t{sum(v == x for v in lb.values())}\t{r[0]}\t{r[1]}\t{r[1] / r[0]:.4f}\t{r[2]}\t{r[3]}\t{r[3] / max(1, r[2]):.4f}\t{r[4] / 1e6:.1f}\n")
