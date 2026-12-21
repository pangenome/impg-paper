"""Shared by 05-human-split.py and 10-chain-filters.py: off-target hits split into PARALOG and REPEAT intervals (rule in 05-human-split.py)."""
import sys
from collections import defaultdict as D
log = lambda m: print(m, file=sys.stderr, flush=True)
def union(v):
    o = []
    for a, b in sorted(v):
        if o and a <= o[-1][1]: o[-1][1] = max(o[-1][1], b)
        else: o.append([a, b])
    return o
def ov(u, w):
    i = j = n = 0
    while i < len(u) and j < len(w):
        n += max(0, min(u[i][1], w[j][1]) - max(u[i][0], w[j][0]))
        if u[i][1] < w[j][1]: i += 1
        else: j += 1
    return n
def hits(H, CH):
    reg = {r[0]: r for r in [l.rstrip("\n").split("\t") for l in open(f"{CH}/regions/regions.tsv")][1:]}
    rm = D(list)
    for l in open(f"{H}/off/rmsk.regions.bed"):
        c, a, b, k = l.split("\t"); rm[c].append((int(a), int(b)))
    rm = {c: union(v) for c, v in rm.items()}
    rmr = {n: [[max(a, int(r[2])), min(b, int(r[3]))] for a, b in rm.get(r[1], []) if a < int(r[3]) and b > int(r[2])] for n, r in reg.items()}
    pc = D(list); nlow = 0
    for l in open(f"{H}/off/hits.paf"):
        f = l.split("\t"); n = f[0]; c, ab = f[1].rsplit(":", 1); s = int(ab.split("-")[0]) - 1
        if int(f[10]) / int(f[11]) < 0.9: nlow += 1; continue
        ts, te = int(reg[n][2]) + int(f[8]), int(reg[n][2]) + int(f[9])
        pc[(n, f[1])].append((c, s + int(f[3]), s + int(f[4]), te - ts - ov([[ts, te]], rmr[n])))
    P, R = D(list), D(list)
    for (n, _), v in pc.items():
        para = sum(x[3] for x in v) >= 500
        for c, a, b, u in v: (P if para and u >= 50 else R)[(n, c)].append((a, b))
    P = {k: union(v) for k, v in P.items()}; R = {k: union(v) for k, v in R.items()}
    log(f"hits below 0.9 identity dropped: {nlow}; PARALOG {sum(b - a for v in P.values() for a, b in v)} bp, REPEAT {sum(b - a for v in R.values() for a, b in v)} bp")
    return P, R
paralogs = lambda H, CH: hits(H, CH)[0]
