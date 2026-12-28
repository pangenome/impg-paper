#!/usr/bin/env python3
"""impg depth in region mode (one region per sequence) against the independent count: every row (sequence, start, end, depth, samples) against the mask of the record extents (mask.cpp),
and the haplotypes in the cells of the row (all but those of its own sample) against the mask with one bit per haplotype.
Sequences without an alignment are not in the index and get no row: one sample.
Usage: impg depth -b aligned_sequences.bed ... | region.py FASTA.fai ext.mask hap.mask > region.tsv"""
import sys, collections
import numpy as np
off, total = {}, 0
for l in open(sys.argv[1]):
    n, k = l.split("\t")[:2]; off[n] = total; total += int(k)
samples = sorted({n.split("#")[0] for n in off}); m, h = (np.memmap(p, np.uint64, "r") for p in sys.argv[2:4]); assert len(m) == len(h) == total
hap = lambda n: n[:n.index("#", n.index("#") + 1)]; hbit = {x: 1 << i for i, x in enumerate(dict.fromkeys(map(hap, off)))}; mine = {n: sum(b for x, b in hbit.items() if x.split("#")[0] == n.split("#")[0]) for n in off}
head = next(sys.stdin).rstrip("\n").split("\t")[4:]; bit = [1 << samples.index(x) for x in head]
c, cls, rows, last, seen = collections.Counter(), collections.Counter(), 0, (None, 0), set()
for l in sys.stdin:
    f = l.rstrip("\n").split("\t"); n, s, e, d = f[0], int(f[1]), int(f[2]), int(f[3])
    assert s == (last[1] if n == last[0] else 0), l[:80]
    last = n, e; rows += 1; seen.add(n)
    row = sum(b for b, x in zip(bit, f[4:]) if x != "NA"); assert row.bit_count() == d
    own = np.uint64(1 << samples.index(n.split("#")[0])); x = np.asarray(m[off[n] + s:off[n] + e]) | own
    c["bp"] += e - s; c["same samples bp"] += int((x == np.uint64(row)).sum()); c["same number bp"] += int((np.bitwise_count(x) == d).sum())
    row = sum(hbit[y] for y in {hap(y) for x in f[4:] if x != "NA" for y in x.split(";")}) & ~mine[n]; c["same haplotypes bp"] += int(((np.asarray(h[off[n] + s:off[n] + e]) & np.uint64(~mine[n] & (1 << 64) - 1)) == np.uint64(row)).sum())
    cls["47" if d == 47 else "24-46" if d > 23 else "5-23" if d > 4 else "1-4"] += e - s
rest = {n: int(k) for n, k in (l.split("\t")[:2] for l in open(sys.argv[1])) if n not in seen}
assert not any(m[off[n]:off[n] + k].any() for n, k in rest.items())
c["bp in sequences without a row"] = sum(rest.values()); cls["1-4"] += sum(rest.values())
print("rows", rows, sep="\t"); print("bp of all sequences", total, sep="\t")
for k, v in c.items(): print(k, v, f"{v / total:.6f}", sep="\t")
for k in ("47", "24-46", "5-23", "1-4"): print(f"class {k} bp", cls[k], f"{cls[k] / total:.4f}", sep="\t")
