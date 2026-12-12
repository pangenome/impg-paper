#!/usr/bin/env python3
"""Rule (a), fixed a priori (README, "Published truth"): a 100 bp untangle window of a query haplotype is S. paradoxus when its best
identity to a S. paradoxus haplotype exceeds its best identity to a S. cerevisiae haplotype outside the query's clade (missing class = 0,
tie = not S. paradoxus); adjacent or overlapping S. paradoxus windows are merged, no gap is bridged, every call is kept.
DONORS=Sp,Sk (environment) applies the same rule to each listed donor species independently (Sk: S. kudriavzevii); default Sp.
Writes kept segments in the 33-runscore.py format (contig, start, end, donor).
Usage: 49-rule-a.py UNTANGLE_DIR SPECIES CLADES QUERY... > KEPT_TSV"""
import os, sys, time
from collections import defaultdict
UD, SPF, CLF = sys.argv[1:4]; Q = sys.argv[4:]
DON = os.environ.get("DONORS", "Sp").split(",")
NAME = {"Sp": "paradoxus", "Sk": "kudriavzevii"}
log = lambda m: print(time.strftime("[%Y-%m-%d %H:%M:%S %Z] ") + m, file=sys.stderr, flush=True)
hap = lambda n: "#".join(n.split("#")[:2])
sp = {l.split("\t")[0]: l.rstrip("\n").split("\t")[1] for l in open(SPF)}
clade = dict(l.rstrip("\n").split("\t") for l in open(CLF))
for q in Q:
    st = clade[q.split("#")[0]]
    rows = [l.split("\t") for l in open("%s/%s.bedpe" % (UD, q.replace("#", "-"))) if l[0] != "#"]
    for dn in DON:
        best = defaultdict(lambda: [0.0, 0.0])  # (contig, start, end) -> [best Sc outside the clade, best donor]
        for f in rows:
            h = hap(f[3]); s = sp[h]
            k = 1 if NAME[dn] in s else 0 if ("cerevisiae" in s and clade[h.split("#")[0]] != st) else None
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
                        print("%s\t%d\t%d\t%s" % (c, cur[0], cur[1], dn)); n += 1; bp += cur[1] - cur[0]
                    cur = [a, b]
            print("%s\t%d\t%d\t%s" % (c, cur[0], cur[1], dn)); n += 1; bp += cur[1] - cur[0]
        log("%s %s: %d BEDPE rows, %d windows with a donor or out-of-clade S. cerevisiae row, %d donor windows, %d calls, %d bp" %
            (q, dn, len(rows), len(best), sum(len(v) for v in spw.values()), n, bp))
