"""Second offline round on the chain dump of a+b (labels as 10-chain-filters.py), after ratio 0.1 lost spanning pairs and paralogs on human.
Halves: yeast tuning / holdout, human odd / even chromosomes (rules are chosen on yeast tuning and human odd). A chain is dropped when all the conditions of a rule hold:
R<r>: anchors < r x the best chain of the haplotype; L<l>: query span of the chain < l bp; C: at least half of its query span lies under a chain of the
same haplotype with more anchors that itself passes R; F<c>: median occurrence of its syncmers > c copies per haplotype.
edge_pairs: region-haplotype pairs whose homolog chains reach within 1 kb of both region edges; edge_lost: those that no longer do.
copy_bp, false_bp: share of the query span of copy and false chains that is kept. Usage: python3 -I 15-chain-rules.py yeast|human W S CH OUT"""
import sys, gzip, glob
import numpy as np
from collections import defaultdict as D
which, W, S, CH, out = sys.argv[1:]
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
        r = l.rstrip("\n").split("\t"); reg[("grch38#1#" + r[1], int(r[2]), int(r[3]))] = r[0]; half[r[0]] = "odd" if r[1][3:].isdigit() and int(r[1][3:]) % 2 else "even"; strat[r[0]] = r[4]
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
    X.append((lab, a, b, int(f[3]) - int(f[2]), int(f[8]), int(f[9]) - int(f[2]), int(f[10]) - int(f[2]), int(f[11]), *(int(x) / (2 * N) for x in f[12:17]))); key.append((n, hap(f[4]))); ctg.append(k)
X = np.array(X, float); lab, a, b, ql, nq, qs, qe, cov, o0, o10, o25, o50, o100 = X.T
grp = D(list)
for i, k in enumerate(key): grp[k].append(i)
ratio = np.zeros(len(X)); under = {r: np.zeros(len(X), bool) for r in (.05, .1, .2)}
for v in grp.values():
    v = np.array(v); m = nq[v].max(); ratio[v] = nq[v] / m
    for r in under:
        big = [i for i in v if ratio[i] >= r]; u = union([(qs[i], qe[i]) for i in big])
        for i in v:
            if ratio[i] < r: under[r][i] = sum(max(0, min(qe[i], y) - max(qs[i], x)) for x, y in u) >= .5 * (qe[i] - qs[i])
sp = qe - qs; F = {"all": np.ones(len(X), bool)}
for r in (.05, .1, .2):
    R = ratio < r; F[f"R{r}"] = ~R; F[f"R{r}C"] = ~(R & under[r])
    for L in (1000, 2000, 3000, 5000):
        F[f"R{r}L{L}"] = ~(R & (sp < L)); F[f"R{r}CL{L}"] = ~(R & under[r] & (sp < L))
    for c in (2, 5, 10): F[f"R{r}CF{c}"] = ~(R & under[r] & (o50 > c)); F[f"R{r}CL2000F{c}"] = ~(R & under[r] & (sp < 2000) & (o50 > c))
H = np.array([half[k[0]] for k in key]); G = np.array([strat[k[0]] for k in key])
def edges(m):
    lo, hi = set(), set()
    for i in np.flatnonzero(m & (lab == 0)):
        if qs[i] < 1000: lo.add(key[i])
        if qe[i] > ql[i] - 1000: hi.add(key[i])
    return lo & hi
E = edges(F["all"]); hs = {}
with open(out, "w") as o:
    o.write("half\tstratum\trule\tedge_pairs\tedge_lost\tcopy_bp\tfalse_bp\tfalse_chains\n")
    lost = {f: E - edges(m) for f, m in F.items()}
    for h in sorted(set(H)):
        for g in ["all"] + sorted(set(G)):
            s = (H == h) & ((G == g) | (g == "all")); ok = lambda k: half[k[0]] == h and g in ("all", strat[k[0]])
            for f, m in F.items():
                w = lambda c: sp[s & m & (lab == c)].sum() / max(sp[s & (lab == c)].sum(), 1)
                o.write(f"{h}\t{g}\t{f}\t{sum(map(ok, E))}\t{sum(map(ok, lost[f]))}\t{w(1):.4f}\t{w(2):.4f}\t{(s & m & (lab == 2)).sum() / max((s & (lab == 2)).sum(), 1):.4f}\n")
