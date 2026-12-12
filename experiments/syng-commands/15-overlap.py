#!/usr/bin/env python3
"""Per region: SYNG and PAF homolog intervals (impg query -o bed), their bp (merged per contig), the bp both report, and the SYNG
intervals off the query's chromosome (other chromosomes of a haplotype). Usage: 15-overlap.py REGIONS_BED DIR > TSV"""
import sys
from collections import defaultdict
bed, d = sys.argv[1:3]
def load(p):
    iv = defaultdict(list)
    for l in open(p):
        f = l.split("\t"); iv[f[0]].append((int(f[1]), int(f[2])))
    n = sum(len(v) for v in iv.values())
    m = {}
    for c, v in iv.items():
        v.sort(); out = []
        for s, e in v:
            if out and s <= out[-1][1]: out[-1][1] = max(out[-1][1], e)
            else: out.append([s, e])
        m[c] = out
    return n, m
bp = lambda m: sum(e - s for v in m.values() for s, e in v)
def inter(a, b):
    t = 0
    for c in a:
        for s, e in a[c]:
            for x, y in b.get(c, []):
                t += max(0, min(e, y) - max(s, x))
    return t
print("region\tsyng_intervals\tpaf_intervals\tsyng_bp\tpaf_bp\tboth_bp\tpaf_bp_in_syng\tsyng_bp_off_chromosome")
tot = [0] * 6
for l in open(bed):
    c, s, e, n = l.split()[:4]
    ns, ms = load("%s/%s.syng.bed" % (d, n)); np_, mp = load("%s/%s.paf.bed" % (d, n))
    chrom = c.split("#")[-1]
    off = sum(e2 - s2 for k, v in ms.items() if k.split("#")[-1].split("_")[0] != chrom for s2, e2 in v)
    row = [ns, np_, bp(ms), bp(mp), inter(ms, mp), off]
    tot = [a + b for a, b in zip(tot, row)]
    print("%s\t%d\t%d\t%d\t%d\t%d\t%.4f\t%d" % (n, *row[:5], row[4] / max(row[3], 1), row[5]))
print("all\t%d\t%d\t%d\t%d\t%d\t%.4f\t%d" % (*tot[:5], tot[4] / max(tot[3], 1), tot[5]))
