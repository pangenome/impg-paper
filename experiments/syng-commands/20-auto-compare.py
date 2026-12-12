#!/usr/bin/env python3
"""Compare untangle -w auto outputs: cut points of run B against run A (count, distance of each B cut to the nearest A cut on the same
query), and per query bp the rank-1 target haplotype (sample#hap of ref.name; bp with no rank-1 row are 'none') of each pair of runs.
Usage: 20-auto-compare.py FAI NAME=DIR/PREFIX ... (first two are A and B; .cuts.tsv and .bedpe after the prefix)"""
import sys, bisect, time
import numpy as np
log = lambda m: print("[%s] %s" % (time.strftime("%F %T %Z"), m), file=sys.stderr)
ln = {l.split()[0]: int(l.split()[1]) for l in open(sys.argv[1])}
runs = [a.split("=", 1) for a in sys.argv[2:]]
def cuts(p):
    c = {}
    for l in open(p + ".cuts.tsv"):
        if l.startswith("#"): continue
        q, x = l.split(); c.setdefault(q, []).append(int(x))
    return {q: sorted(v) for q, v in c.items()}
def rank1(p):
    codes, arr = {"none": 0}, {}
    for l in open(p + ".bedpe"):
        if l.startswith("#"): continue
        f = l.rstrip("\n").split("\t")
        if f[9] != "1": continue
        h = "#".join(f[3].split("#")[:2])
        a = arr.setdefault(f[0], np.zeros(ln[f[0]], dtype=np.int32))
        a[int(f[1]):int(f[2])] = codes.setdefault(h, len(codes))
    return {q: (a, codes) for q, a in arr.items()}
(na, pa), (nb, pb) = runs[:2]
ca, cb = cuts(pa), cuts(pb)
d = []
for q, v in cb.items():
    a = ca.get(q, [])
    for x in v:
        i = bisect.bisect_left(a, x)
        d.append(min([abs(x - a[j]) for j in (i - 1, i) if 0 <= j < len(a)] or [10**9]))
d = np.array(d)
print("cut points\t%s %d\t%s %d\t%s cuts within 0/100/1000 bp of a %s cut: %d/%d/%d of %d, median distance %d" % (
    na, sum(map(len, ca.values())), nb, len(d), nb, na, (d == 0).sum(), (d <= 100).sum(), (d <= 1000).sum(), len(d), np.median(d)))
r = {n: rank1(p) for n, p in runs}
qs = sorted(ca)  # the queries of run A
for i in range(len(runs)):
    for j in range(i + 1, len(runs)):
        x, y = runs[i][0], runs[j][0]; same = tot = 0
        for q in qs:
            if q not in r[x] or q not in r[y]: tot += ln[q]; continue
            (a, cx), (b, cy) = r[x][q], r[y][q]
            nx = np.array(sorted(cx, key=cx.get)); ny = np.array(sorted(cy, key=cy.get))
            same += int((nx[a] == ny[b]).sum()); tot += ln[q]
        print("rank-1 haplotype\t%s vs %s\tsame on %d of %d bp (%.4f)" % (x, y, same, tot, same / tot))
log("end")
