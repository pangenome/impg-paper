#!/usr/bin/env python3
"""What the merge tolerance of impg depth does to the depth of the rows: each row of the paper run against the rows of the run without merging that it holds.
Usage: merge.py DEPTH_DIR > merge.tsv   (rows: PREFIX.depth.tsv, anchors: PREFIX.depthN.bed)"""
import sys, collections
D = sys.argv[1]
def rows(p):
    bed = {}
    for l in open(f"{D}/{p}.depth.tsv"):
        if l[0] == "#": continue
        c = l.rstrip("\n").split("\t"); d = int(c[2])
        if d not in bed: bed[d] = open(f"{D}/{p}.depth{d}.bed")
        n, s, e = next(bed[d]).split("\t")
        assert int(e) - int(s) == int(c[1])
        yield n, int(s), int(e), d, sum(int(b) - int(a) for a, b in (x.rsplit(":", 1)[1].split("-") for x in c[3:] if x != "NA"))
name = lambda d: "47" if d == 47 else "24-46" if d > 23 else "5-23" if d > 4 else "1-4"
small = rows("nomerge"); one = next(small, None)
bp, n = collections.Counter(), collections.Counter()
for q, s, e, d, b in rows("paper"):
    kids = []
    while one and one[0] == q and s <= one[1] and one[2] <= e: kids.append(one); one = next(small, None)
    assert kids and kids[0][1] == s and kids[-1][2] == e and sum(k[4] for k in kids) == b
    top = max(k[3] for k in kids)
    n["rows"] += 1; n["merged rows"] += len(kids) > 1; n["rows deeper than every part"] += d > top
    for k in kids:
        bp["all"] += k[4]
        bp["in rows deeper than every part"] += k[4] * (d > top)
        bp[f"class {name(d)}, in rows deeper than every part"] += k[4] * (d > top)
        bp[f"class {name(d)}, part with {k[3] if d == 47 else name(k[3])} samples"] += k[4]
assert one is None
for k, v in n.items(): print(k, v, sep="\t")
for k, v in sorted(bp.items()): print(k, v, f"{v / bp['all']:.4f}", sep="\t")
