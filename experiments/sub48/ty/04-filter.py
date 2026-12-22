#!/usr/bin/env python3
"""Share of the Ty bp aligned between different chromosomes that the sweepga filter keeps.
Usage: 04-filter.py RAW_PAF FILTERED_PAF REPEATS_BED. A Ty record has >= 50% of its query or target span in Ty/LTR intervals (as sweepga-filter/records.py)."""
import sys, re, bisect, collections
key = lambda c: (c[0], c[2], c[3], c[4], c[5], c[7], c[8])
flt = collections.Counter(key(l.split("\t", 9)) for l in open(sys.argv[2])); nf = sum(flt.values())
rep = collections.defaultdict(list)
for l in open(sys.argv[3]):
    c = l.split("\t")
    if c[3] in ("Ty", "LTR"): rep[c[0]].append((int(c[1]), int(c[2])))
for k, v in rep.items():
    m = []
    for s, e in sorted(v):
        if m and s <= m[-1][1]: m[-1][1] = max(m[-1][1], e)
        else: m.append([s, e])
    rep[k] = m
def ty(q, s, e):
    iv = rep.get(q, []); i = max(0, bisect.bisect_left(iv, [s]) - 1); n = 0
    while i < len(iv) and iv[i][0] < e: n += max(0, min(e, iv[i][1]) - max(s, iv[i][0])); i += 1
    return 2 * n >= e - s
chrom = lambda s: re.sub(r"_\d+$", "", s.split("#")[2])
n, bp, seen = collections.Counter(), collections.Counter(), 0
for l in open(sys.argv[1]):
    c = l.split("\t", 9); k = key(c); kept = flt[k] > 0
    if kept: flt[k] -= 1; seen += 1
    s, e = int(c[2]), int(c[3])
    if c[0] == c[5]: continue
    g = ("Ty" if ty(c[0], s, e) or ty(c[5], int(c[7]), int(c[8])) else "non-Ty", "same" if chrom(c[0]) == chrom(c[5]) else "other")
    n[g, kept] += 1; bp[g, kept] += e - s
print("content", "chromosome", "raw_records", "raw_bp", "kept_records", "kept_bp", "kept_bp_fraction", sep="\t")
for g in sorted({k[0] for k in n}):
    b = bp[g, True] + bp[g, False]; print(*g, n[g, True] + n[g, False], b, n[g, True], bp[g, True], f"{bp[g, True] / b:.4f}", sep="\t")
print(f"filtered records {nf}, found in raw {seen}", file=sys.stderr)
