#!/usr/bin/env python3
"""The (base, sample) pairs that minimap2 sens aligns and the unfiltered FastGA PAF does not, and those that FastGA aligns with other seeds or limits (07-why.sh), all 48 haplotypes and S288C alone.
Copies: alignments of the base to the other haplotype when minimap2 keeps every chain (MASK_DIR/copies.1 to .3, for AIS the haplotype with more).
Usage: seeds.py FASTA.fai MASK_DIR RUN_DIR RUN... > seeds.tsv"""
import sys, collections
import numpy as np
fai, M, D, runs = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
names = [l.split("\t")[:2] for l in open(fai)]; total = sum(int(k) for _, k in names); samples = sorted({n.split("#")[0] for n, _ in names}); ref = np.uint64(1 << samples.index("S288C"))
to = [samples.index(h.split("#")[0]) for h in dict.fromkeys(n.rsplit("#", 1)[0] for n, _ in names)]; every = np.uint64((1 << len(samples)) - 1)
mm = lambda p: np.memmap(p, np.uint64, "r", shape=(total,))
m = {s: mm(f"{M}/{s}.mask") for s in ("sens", "raw", "raw.ext")} | {r: mm(f"{D}/{r}.mask") for r in runs} | {k: mm(f"{M}/copies.{k}") for k in (1, 2, 3)}
def by_sample(x):   # one bit per haplotype to one bit per sample
    r = np.zeros(len(x), np.uint64)
    for h, s in enumerate(to): r |= ((x >> np.uint64(h)) & np.uint64(1)) << np.uint64(s)
    return r
c = collections.Counter(); off = 0
for n, k in names:
    a, b = off, off + int(k); off = b; own = np.uint64(1 << samples.index(n.split("#")[0])); others = every & ~own
    x = {s: np.asarray(v[a:b]) & others if isinstance(s, str) else by_sample(np.asarray(v[a:b])) & others for s, v in m.items()}
    copies = {"0": others & ~x[1], "1": x[1] & ~x[2], "2": x[2] & ~x[3], "3 or more": x[3]}
    for what, y in (("minimap2 sens and FastGA", x["sens"] & x["raw"]), ("minimap2 sens, not FastGA", x["sens"] & ~x["raw"]), ("FastGA, not minimap2 sens", x["raw"] & ~x["sens"])):
        for q, z in copies.items():
            for pairs, on in (("all", others), ("S288C and the others", others if own == ref else ref)):
                w = y & z & on; c[pairs, what, q, "all"] += int(np.bitwise_count(w).sum())
                for r in ["raw.ext", *runs]: c[pairs, what, q, r] += int(np.bitwise_count(w & x[r]).sum())
print("haplotypes", "pairs", "copies", "all", "in the extents of FastGA before the filter", *(f"found by {r}" for r in runs), sep="\t")
for p, w, q in dict.fromkeys(k[:3] for k in c): print(p, w, q, *(c[p, w, q, r] for r in ["all", "raw.ext", *runs]), sep="\t")
