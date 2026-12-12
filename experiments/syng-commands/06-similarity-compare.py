#!/usr/bin/env python3
"""Per region of BED, the homolog intervals (group.a) of two impg similarity outputs: each SYNG interval is matched to the PAF interval
on the same sequence with the largest overlap. Prints per region the intervals of each, matched, their bp, and over the pairs of matched
intervals the median and largest |difference| of estimated.identity, then the pairs with the 10 largest differences.
Usage: 06-similarity-compare.py BED SYNG.tsv PAF.tsv"""
import sys, time, statistics
from collections import defaultdict
log = lambda m: print("[%s] %s" % (time.strftime("%FT%T%z"), m), file=sys.stderr)
bed, fs, fp = sys.argv[1:]
regions = [(f[0], int(f[1]), int(f[2]), f[3]) for f in (l.split() for l in open(bed))]
def load(p):
    g = defaultdict(set); ident = defaultdict(dict)
    for i, l in enumerate(open(p)):
        f = l.rstrip("\n").split("\t")
        if i == 0: h = {k: j for j, k in enumerate(f)}; continue
        r = (f[0], int(f[1]), int(f[2])); a, b = f[h["group.a"]], f[h["group.b"]]
        g[r].add(a); ident[r][(a, b)] = float(f[h["estimated.identity"]])
    log("%s: %d regions, %d pairs" % (p, len(g), sum(map(len, ident.values()))))
    return g, ident
def iv(x):
    c, r = x.rsplit(":", 1); s, e = map(int, r.split("-")); return c, s, e
gs, js = load(fs); gp, jp = load(fp)
print("region\tname\tsyng_intervals\tpaf_intervals\tmatched\tsyng_bp\tpaf_bp\tmatched_pairs\tmedian_abs_diff\tmax_abs_diff")
big = []
for c, s, e, name in regions:
    r = (c, s, e); m = {}
    for a in gs[r]:
        ca, sa, ea = iv(a)
        best = max(((min(ea, eb) - max(sa, sb), b) for b in gp[r] for cb, sb, eb in [iv(b)] if cb == ca), default=(0, None))
        if best[0] > 0: m[a] = best[1]
    d = [(abs(v - jp[r][(m[a], m[b])]), a, b, v, jp[r][(m[a], m[b])]) for (a, b), v in js[r].items() if a < b and a in m and b in m and (m[a], m[b]) in jp[r]]
    bp = lambda xs: sum(iv(x)[2] - iv(x)[1] for x in xs)
    print("%s:%d-%d\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%s\t%s" % (c, s, e, name, len(gs[r]), len(gp[r]), len(m), bp(gs[r]), bp(gp[r]), len(d),
          "%.4f" % statistics.median(x[0] for x in d) if d else "NA", "%.4f" % max(x[0] for x in d) if d else "NA"))
    big += [(x[0], name) + x[1:] for x in d]
print("# pairs with the largest |difference| of estimated.identity: diff region syng_a syng_b syng_identity paf_identity")
for x in sorted(big, reverse=True)[:10]: print("%.4f\t%s\t%s\t%s\t%.4f\t%.4f" % x)
log("end")
