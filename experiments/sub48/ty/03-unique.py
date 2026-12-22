#!/usr/bin/env python3
"""Ty/LTR bp of sub48 that the S288C#0 tiles reach on another chromosome, or on the same one, each base counted once.
Usage: 03-unique.py REPEATS_BED METHOD=ROWS_TSV..."""
import sys, collections
def merge(iv):
    o = []
    for s, e in sorted(iv):
        if o and s <= o[-1][1]: o[-1][1] = max(o[-1][1], e)
        else: o.append([s, e])
    return o
def inter(a, b):
    i = j = n = 0
    while i < len(a) and j < len(b):
        n += max(0, min(a[i][1], b[j][1]) - max(a[i][0], b[j][0]))
        if a[i][1] < b[j][1]: i += 1
        else: j += 1
    return n
rep = collections.defaultdict(list)
for l in open(sys.argv[1]):
    c = l.split("\t")
    if c[3] in ("Ty", "LTR"): rep[c[0]].append((int(c[1]), int(c[2])))
rep = {k: merge(v) for k, v in rep.items()}
for name, keep in (("Ty_LTR", 0), ("copies_5kb", 5000)):
    r = {k: [x for x in v if x[1] - x[0] >= keep] for k, v in rep.items()}
    tot = sum(e - s for v in r.values() for s, e in v); n = sum(map(len, r.values()))
    for a in sys.argv[2:]:
        m, f = a.split("="); rows = collections.defaultdict(list)
        for l in open(f):
            c = l.split("\t")
            if c[7] in ("same", "other", "self"): rows[c[7], c[3]].append((int(c[4]), int(c[5])))
        for kind in ("same", "other"):
            bp = sum(inter(merge(rows[kind, k]), v) for k, v in r.items() if (kind, k) in rows)
            print(name, m, kind, n, tot, bp, f"{bp / tot:.4f}", sep="\t")
