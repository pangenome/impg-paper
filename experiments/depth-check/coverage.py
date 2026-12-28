#!/usr/bin/env python3
"""S288C bases with a homolog in each other sample, per set of alignments: shows how many bases of the outgroup species each minimap2 setting aligns.
Usage: coverage.py FASTA.fai SPECIES.tsv MASK_DIR SET... > coverage.tsv"""
import sys
import numpy as np
fai, sp, D, sets = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
names = [l.split("\t")[:2] for l in open(fai)]; samples = sorted({n.split("#")[0] for n, _ in names}); total = sum(int(k) for _, k in names)
off, a, b = 0, None, None
for n, k in names:                       # the S288C sequences are contiguous in the FASTA
    if n.startswith("S288C#"): assert b in (None, off); a = off if a is None else a; b = off + int(k)
    off += int(k)
species = {l.split("\t")[0].split("#")[0]: l.rstrip("\n").split("\t")[1] for l in open(sp)}
m = {s: np.array(np.memmap(f"{D}/{s}.mask", np.uint64, "r", shape=(total,))[a:b]) for s in sets}
print("sample", "species", *sets, sep="\t")
for i, x in enumerate(samples):
    if x != "S288C": print(x, species[x], *(int(((m[s] >> np.uint64(i)) & np.uint64(1)).sum()) for s in sets), sep="\t")
