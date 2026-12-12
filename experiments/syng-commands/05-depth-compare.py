#!/usr/bin/env python3
"""Per-base comparison of two impg depth region outputs (-b) over the same BED: a confusion table of depth (SYNG rows, PAF columns),
the bp each sample is present in both, SYNG only or PAF only, and the 10 largest stretches where the depths differ.
Usage: 05-depth-compare.py BED SYNG.depth.tsv PAF.depth.tsv"""
import sys, time
from collections import Counter
import numpy as np
log = lambda m: print("[%s] %s" % (time.strftime("%FT%T%z"), m), file=sys.stderr)
bed, fs, fp = sys.argv[1:]
L = {l.split()[0]: int(l.split()[2]) for l in open(bed)}
def load(p):
    d = {c: np.full(n, -1, np.int8) for c, n in L.items()}; pres = {}; n = 0
    for l in open(p):
        f = l.rstrip("\n").split("\t")
        if l.startswith("#"): samples = f[4:]; pres = {c: np.zeros((len(samples), n_), bool) for c, n_ in L.items()}; continue
        c, s, e = f[0], int(f[1]), int(f[2])
        if (d[c][s:e] != -1).any(): sys.exit("overlapping intervals in %s at %s:%d-%d" % (p, c, s, e))
        d[c][s:e] = int(f[3]); n += 1
        for i, v in enumerate(f[4:]): pres[c][i, s:e] = v != "NA"
    unset = sum(int((a == -1).sum()) for a in d.values())
    log("%s: %d intervals, %d bp without an interval (depth 0)" % (p, n, unset))
    for a in d.values(): a[a == -1] = 0
    return d, pres, samples
ds, ps, ss = load(fs); dp, pp, sp = load(fp)
if ss != sp: sys.exit("sample columns differ: %s vs %s" % (ss, sp))
conf = Counter(); diff = []
for c in L:
    for a in range(6):
        for b in range(6): conf[(a, b)] += int(((ds[c] == a) & (dp[c] == b)).sum())
    ne = np.flatnonzero(ds[c] != dp[c])
    if len(ne):
        br = np.flatnonzero(np.diff(ne) != 1)
        for s, e in zip(np.r_[ne[0], ne[br + 1]], np.r_[ne[br], ne[-1]] + 1): diff.append((e - s, c, int(s), int(e)))
tot = sum(L.values()); same = sum(v for (a, b), v in conf.items() if a == b)
print("# depth agreement: %d of %d bp (%.4f)" % (same, tot, same / tot))
print("syng\\paf\t" + "\t".join(map(str, range(6))))
for a in range(6): print("%d\t%s" % (a, "\t".join(str(conf[(a, b)]) for b in range(6))))
print("sample\tboth_bp\tsyng_only_bp\tpaf_only_bp\tneither_bp")
for i, s in enumerate(ss):
    x = Counter()
    for c in L: x["b"] += int((ps[c][i] & pp[c][i]).sum()); x["s"] += int((ps[c][i] & ~pp[c][i]).sum()); x["p"] += int((~ps[c][i] & pp[c][i]).sum())
    print("%s\t%d\t%d\t%d\t%d" % (s, x["b"], x["s"], x["p"], tot - x["b"] - x["s"] - x["p"]))
print("# largest stretches with different depth: chrom start end bp syng_depth paf_depth")
for n, c, s, e in sorted(diff, reverse=True)[:10]: print("%s\t%d\t%d\t%d\t%d\t%d" % (c, s, e, n, ds[c][s], dp[c][s]))
log("end")
