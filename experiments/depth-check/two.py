#!/usr/bin/env python3
"""How often a filtered FastGA file still has two or more alignments of a base to one other haplotype (mask.cpp, mode copies: one bit per target haplotype).
Usage: two.py FASTA.fai MASK_PREFIX > two.tsv"""
import sys
import numpy as np
seqs = [l.split("\t")[:2] for l in open(sys.argv[1])]; hap = lambda n: "#".join(n.split("#")[:2]); bit = {h: np.uint64(1 << i) for i, h in enumerate(dict.fromkeys(hap(n) for n, _ in seqs))}
one, two = (np.memmap(f"{sys.argv[2]}.{k}", np.uint64, "r") for k in (1, 2)); off = 0; t = np.zeros(3, np.int64)
for n, k in seqs:
    a, b = (np.asarray(m[off:off + int(k)]) & ~bit[hap(n)] for m in (one, two)); off += int(k); t += int(np.bitwise_count(a).sum()), int(np.bitwise_count(b).sum()), np.count_nonzero(b)
assert off == len(one)
print("pairs of a query base and another haplotype with an alignment", t[0], sep="\t"); print("of these with two or more alignments", t[1], f"{t[1] / t[0]:.4%}", sep="\t"); print("bases with such a haplotype", t[2], f"{t[2] / off:.4%}", sep="\t")
