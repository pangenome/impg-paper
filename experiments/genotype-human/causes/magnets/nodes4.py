# graph programs, one region: the nodes that decide the calls that are not ties: length, place on GRCh38, copies in the called and in the true pair, reads against expected reads in the wrong people, in the right people that carry the node and in the people without it
# nodes4.py TEST PROGRAM REGION
import sys, collections, gzip, statistics as st, numpy as np
from g2 import *
t, p, r = sys.argv[1:4]; z = CaseG(t, p, r); w = z.w; D = collections.defaultdict(list); g0 = int(r.split("_")[1])
pt = PANEL.get(t, t); gf = f"{MG[pt]}/cosigt/{r}/view/{r}.gfa.gz" if p == "COSIGT" else f"{MG[pt]}/{AL[p]}/{r}/g.gfa"; seq = {}; path = {}
for l in (gzip.open(gf, "rt") if gf.endswith("gz") else open(gf)):
    if l[0] == "S": f = l.rstrip("\n").split("\t"); seq[f[1]] = f[2]
    elif l[0] == "P": f = l.rstrip("\n").split("\t"); path[f[1]] = [x for x in f[2].split(",")]
key = lambda n: n.replace("node.", ""); ref = next(k for k in path if k.startswith("grch38#")); pos = {}
def where(node):   # nearest GRCh38 node on a path that carries it
    if not pos:
        x = g0
        for y in path[ref]: pos.setdefault(y[:-1], x); x += len(seq[y[:-1]])
    if node in pos: return pos[node], "on GRCh38"
    for k, v in path.items():
        n = [y[:-1] for y in v]
        if node in n:
            i = n.index(node); 
            for d in range(1, len(n)):
                for j in (i - d, i + d):
                    if 0 <= j < len(n) and n[j] in pos: return pos[n[j]], "beside"
    return -1, "?"
EX = {q: z.expected(v) for q, v in z.P.items()}; bad = [q for q, v in z.P.items() if v["bad"]]
for q in bad:
    v = z.P[q]; x = v["x"]; ex, T2, d = EX[q]; P = z.M[v["cl"][0]] + z.M[v["cl"][1]]; df = (P != T2) & (w > 0)
    if not df.any(): continue
    qq = float((w * T2 * T2).sum()); xq = float((w * x * T2).sum()); D1 = w * (x * (P - T2) / xq - (P * P - T2 * T2) / (2 * qq))
    for k in np.flatnonzero((D1 > 1e-12) & df): D[k].append((D1[k], q, P[k], T2[k], x[k] / d))
tot = sum(a[0] for v in D.values() for a in v); print(t, p, r, "people", len(z.P), "wrong", len(bad), "depth per copy median", round(st.median(e[2] for e in EX.values()), 1), "| scored variable nodes", int(((z.M != z.M[0]).any(0) & (w > 0)).sum()), "| nodes that push", len(D))
for k, L in sorted(D.items(), key=lambda y: -sum(a[0] for a in y[1]))[:12]:
    s = seq[key(z.nd[k])]; ca = [z.P[q]["x"][k] / (EX[q][1][k] * EX[q][2]) for q, v in z.P.items() if not v["bad"] and EX[q][1][k] > 0 and EX[q][2]]; no = [z.P[q]["x"][k] / EX[q][2] for q, v in z.P.items() if EX[q][1][k] == 0 and EX[q][2]]; x, how = where(key(z.nd[k]))
    print(f"  node {z.nd[k]} length {z.ln[k]} GC {sum(c in 'GCgc' for c in s) / len(s):.2f} at {x} ({how}) carried by {int((z.M[:, k] > 0).sum())} of {len(z.names)} max copies {int(z.M[:, k].max())} | people {len(L)} share {sum(a[0] for a in L) / tot:.3f} | copies called/true {collections.Counter((int(a[2]), int(a[3])) for a in L).most_common(3)} | reads in copies of depth: wrong {st.median(a[4] for a in L):.2f}; right carriers, seen/expected {st.median(ca) if ca else float('nan'):.2f} (n {len(ca)}); people without it {st.median(no) if no else float('nan'):.2f} (n {len(no)})")
