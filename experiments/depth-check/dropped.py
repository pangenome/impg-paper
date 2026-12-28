#!/usr/bin/env python3
"""The (anchor base, sample) pairs that claims.cpp calls "later": the row leaves the sample out although no earlier row reports the homolog base.
Splits them by whether another alignment of the same sample at the same base leads to a base reported earlier, and lists the longest runs without one.
Usage: dropped.py FASTA.fai DEPTH_DIR MASK_DIR > dropped.tsv"""
import sys, collections
import numpy as np
fai, D, M = sys.argv[1:4]
off, total = {}, 0
for l in open(fai):
    n, k = l.split("\t")[:2]; off[n] = total; total += int(k)
m = {k: np.memmap(f"{M}/claims.{k}", np.uint64, "r") for k in ("later", "earlier", "linear", "gap")}
assert all(len(x) == total for x in m.values())
c = collections.Counter(); runs = collections.Counter()
for d in range(1, 48):
    for l in open(f"{D}/nomerge.depth{d}.bed"):
        n, s, e = l.split("\t"); a, b = off[n] + int(s), off[n] + int(e)
        x = np.asarray(m["later"][a:b])
        if not x.any(): continue
        only = x & ~(np.asarray(m["earlier"][a:b]) | np.asarray(m["linear"][a:b]) | np.asarray(m["gap"][a:b]))
        c["anchor bp with such a sample"] += int((x != 0).sum())
        c["pairs"] += int(np.bitwise_count(x).sum()); c["pairs without another alignment of the sample"] += int(np.bitwise_count(only).sum())
        c["anchor bp with a pair that another alignment explains"] += int((x != only).sum())
        for i in range(47):
            q = np.diff(np.concatenate(([0], ((only >> np.uint64(i)) & np.uint64(1)).astype(np.int8), [0])))
            for u, v in zip(np.flatnonzero(q == 1), np.flatnonzero(q == -1)): runs[int(v - u)] += 1
for k, v in c.items(): print(k, v, sep="\t")
print("pairs with another alignment of the sample that an earlier row reports", c["pairs"] - c["pairs without another alignment of the sample"], sep="\t")
for k, v in sorted(runs.items()): print(f"runs of {k} bp without another alignment", v, sep="\t")
