#!/usr/bin/env python3
"""The tracks of Fig. 5a (haplotypes per species in bins of 1 kb, species_depth.py on the rows of impg depth -b) against the mask with one bit per haplotype (mask.cpp).
Usage: tracks.py FASTA.fai hap.mask SPECIES.tsv species_depth.REF.1kb.tsv ... > tracks.tsv"""
import sys
import numpy as np
off, size, total = {}, {}, 0
for l in open(sys.argv[1]):
    n, k = l.split("\t")[:2]; off[n] = total; size[n] = int(k); total += int(k)
hap = lambda n: "#".join(n.split("#")[:2]); bit = {x: 1 << i for i, x in enumerate(dict.fromkeys(map(hap, off)))}
m = np.memmap(sys.argv[2], np.uint64, "r"); assert len(m) == total
species = dict(l.rstrip("\n").split("\t") for l in open(sys.argv[3]))
print("table", "bins", "bp", "bp of these chromosomes", "values", "equal values", "largest difference", sep="\t")
for t in sys.argv[4:]:
    head, *rows = [l.rstrip("\n").split("\t") for l in open(t)]; masks = [np.uint64(sum(b for x, b in bit.items() if species[x] == s)) for s in head[3:]]; bp = equal = 0; far = 0.0
    for n, a, b, *v in rows:
        x = np.asarray(m[off[n] + int(a):off[n] + int(b)]) | np.uint64(bit[hap(n)]); bp += len(x)
        for s, y in zip(masks, v): d = abs(np.bitwise_count(x & s).mean() - float(y)); equal += d < 0.000501; far = max(far, d)
    print(t.split("/")[-1], len(rows), bp, sum(size[n] for n in {r[0] for r in rows}), len(rows) * len(masks), equal, f"{far:.6f}", sep="\t")
