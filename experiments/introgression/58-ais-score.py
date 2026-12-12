#!/usr/bin/env python3
"""Score kept segments (contig, start, end, donor) of AIS#1 and AIS#2 on the AIS truth (56-ais-truth.py). Per region: found (an S. kudriavzevii
call overlaps it), recall (S. kudriavzevii call bp inside it over its bp). False bp: call bp of any donor on AIS#1 and AIS#2 that is neither
S. kudriavzevii inside a truth region nor inside a breakpoint zone, split into interior and within 30 kb of a contig end (calls of one donor
merged first). Prints one row per region and one total row.
Usage: 58-ais-score.py TRUTH ZONES FAI LABEL KEPT"""
import sys, time
from collections import defaultdict
TR, ZO, FAI, LAB, KEPT = sys.argv[1:6]
END = 30000
log = lambda m: print(time.strftime("[%Y-%m-%d %H:%M:%S %Z] ") + m, file=sys.stderr, flush=True)
lens = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(FAI)}
truth = [l.rstrip("\n").split("\t")[:4] for l in list(open(TR))[1:]]
zones = defaultdict(list)
for l in list(open(ZO))[1:]:
    c, a, b = l.split("\t")[:3]; zones[c].append((int(a), int(b)))

def merge(iv):
    out = []
    for a, b in sorted(iv):
        if out and a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return out

def cut(iv, rm):
    """intervals iv minus intervals rm"""
    out = []
    for a, b in iv:
        cur = [(a, b)]
        for x, y in rm:
            cur = [p for s, e in cur for p in ((s, min(e, x)), (max(s, y), e)) if p[1] > p[0]]
        out += cur
    return out

calls = defaultdict(list)
n = 0
for l in open(KEPT):
    c, a, b, d = l.rstrip("\n").split("\t")[:4]
    if c.startswith(("AIS#1#", "AIS#2#")):
        calls[c, d].append((int(a), int(b))); n += 1
log("%s: %d kept segments on AIS#1 and AIS#2, %s" % (LAB, n, {d: sum(b - a for (c, dd), v in calls.items() if dd == d for a, b in merge(v)) for d in sorted({d for c, d in calls})}))
print("label\tregion\tregion_bp\tfound\tsk_bp_inside\trecall\tfalse_interior_bp\tfalse_end30kb_bp")
tot = [0, 0, 0]
for c, a, b, d in truth:
    a, b = int(a), int(b)
    ins = sum(max(0, min(b, y) - max(a, x)) for x, y in merge(calls[c, "Sk"]))
    print("%s\t%s:%d-%d\t%d\t%s\t%d\t%.4f\t\t" % (LAB, c, a, b, b - a, "yes" if ins else "no", ins, ins / (b - a)))
    tot[0] += b - a; tot[1] += ins; tot[2] += bool(ins)
fi = fe = 0
for (c, d), v in calls.items():
    rm = zones[c] + ([(int(a), int(b)) for cc, a, b, dd in truth if cc == c] if d == "Sk" else [])
    for a, b in cut(merge(v), rm):
        e = [(0, min(END, lens[c])), (max(0, lens[c] - END), lens[c])]
        inend = sum(max(0, min(b, y) - max(a, x)) for x, y in merge(e))
        fe += inend; fi += b - a - inend
print("%s\tall\t%d\t%d of %d\t%d\t%.4f\t%d\t%d" % (LAB, tot[0], tot[2], len(truth), tot[1], tot[1] / tot[0], fi, fe))
log("%s: %d of %d regions found, recall %.4f, false %d interior, %d end" % (LAB, tot[2], len(truth), tot[1] / tot[0], fi, fe))
