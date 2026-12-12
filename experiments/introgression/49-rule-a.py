#!/usr/bin/env python3
"""Rule (a), fixed a priori (README, "Published truth"): a 100 bp untangle window of a query haplotype is S. paradoxus when its best
identity to a S. paradoxus haplotype exceeds its best identity to a S. cerevisiae haplotype outside the query's clade (missing class = 0,
tie = not S. paradoxus); adjacent or overlapping S. paradoxus windows are merged, no gap is bridged, every call is kept.
Writes kept segments in the 33-runscore.py format (contig, start, end, Sp).
Usage: 49-rule-a.py UNTANGLE_DIR SPECIES CLADES QUERY... > KEPT_TSV"""
import sys, time
from collections import defaultdict
UD, SPF, CLF = sys.argv[1:4]; Q = sys.argv[4:]
log = lambda m: print(time.strftime("[%Y-%m-%d %H:%M:%S %Z] ") + m, file=sys.stderr, flush=True)
hap = lambda n: "#".join(n.split("#")[:2])
sp = {l.split("\t")[0]: l.rstrip("\n").split("\t")[1] for l in open(SPF)}
clade = dict(l.rstrip("\n").split("\t") for l in open(CLF))
for q in Q:
    st = clade[q.split("#")[0]]
    best = defaultdict(lambda: [0.0, 0.0])  # (contig, start, end) -> [best Sc outside the clade, best Sp]
    rows = 0
    for l in open("%s/%s.bedpe" % (UD, q.replace("#", "-"))):
        if l[0] == "#":
            continue
        f = l.split("\t"); rows += 1
        h = hap(f[3]); s = sp[h]
        k = 1 if "paradoxus" in s else 0 if ("cerevisiae" in s and clade[h.split("#")[0]] != st) else None
        if k is None:
            continue
        w = (f[0], int(f[1]), int(f[2]))
        best[w][k] = max(best[w][k], float(f[10]))
    spw = defaultdict(list)
    for (c, a, b), (sc, p) in best.items():
        if p > sc:
            spw[c].append((a, b))
    n = bp = 0
    for c in sorted(spw):
        cur = None
        for a, b in sorted(spw[c]):
            if cur and a <= cur[1]:
                cur[1] = max(cur[1], b)
            else:
                if cur:
                    print("%s\t%d\t%d\tSp" % (c, cur[0], cur[1])); n += 1; bp += cur[1] - cur[0]
                cur = [a, b]
        print("%s\t%d\t%d\tSp" % (c, cur[0], cur[1])); n += 1; bp += cur[1] - cur[0]
    log("%s: %d BEDPE rows, %d windows with a S. paradoxus or out-of-clade S. cerevisiae row, %d S. paradoxus windows, %d calls, %d bp" %
        (q, rows, len(best), sum(len(v) for v in spw.values()), n, bp))
