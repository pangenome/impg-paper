#!/usr/bin/env python3
"""Samples per base by distance to the nearest end of a chromosome, per set of alignments: is 30 kb a fair limit for "chromosome end"?
Only sequences that are whole chromosomes (no _N suffix) and longer than 200 kb, no mitochondrion.
Usage: ends.py FASTA.fai MASK_DIR SET... > ends.tsv"""
import sys, collections
import numpy as np
fai, D, sets = sys.argv[1], sys.argv[2], sys.argv[3:]
seqs = [(l.split("\t")[0], int(l.split("\t")[1])) for l in open(fai)]; samples = sorted({n.split("#")[0] for n, _ in seqs}); total = sum(k for _, k in seqs)
m = {s: np.memmap(f"{D}/{s}.mask", np.uint64, "r", shape=(total,)) for s in sets}
bins = [0, 5, 10, 15, 20, 25, 30, 40, 50, 75, 100]; bp, few, sm = collections.Counter(), collections.Counter(), collections.Counter(); off = kept = 0
for n, k in seqs:
    if not n.rsplit("_", 1)[-1].isdigit() and "#chrMT" not in n and k > 200000:
        kept += 1; own = np.uint64(1 << samples.index(n.split("#")[0])); x = {s: np.bitwise_count(np.asarray(m[s][off:off + k]) | own) for s in sets}
        for i, a in enumerate(bins):
            a *= 1000; b = bins[i + 1] * 1000 if i + 1 < len(bins) else k // 2 + 1
            for part in (slice(a, min(b, k // 2)), slice(max(k - b, k // 2), k - a)):
                bp[i] += part.stop - part.start
                for s in sets: few[i, s] += int((x[s][part] <= 4).sum()); sm[i, s] += int(x[s][part].sum())
    off += k
assert sum(bp.values()) == sum(k for n, k in seqs if not n.rsplit("_", 1)[-1].isdigit() and "#chrMT" not in n and k > 200000)
print("kb_from_the_end", "bp", *(f"{s}_bp_in_at_most_4" for s in sets), *(f"{s}_mean_samples" for s in sets), sep="\t")
for i, a in enumerate(bins): print(f"{a}-{bins[i + 1]}" if i + 1 < len(bins) else f"{a} or more", bp[i], *(few[i, s] for s in sets), *(f"{sm[i, s] / bp[i]:.2f}" for s in sets), sep="\t")
print(kept, "sequences", file=sys.stderr)
