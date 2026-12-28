#!/usr/bin/env python3
"""The intervals of each sample in a mask file must equal those that bedtools merged from the same PAF.
Usage: control.py FASTA.fai MASK BED   (BED: SEQUENCE@SAMPLE, start, end)"""
import sys, collections
import numpy as np
fai, mask, bed = sys.argv[1:4]
off, size, total = {}, {}, 0
for l in open(fai):
    n, k = l.split("\t")[:2]; off[n] = total; size[n] = int(k); total += int(k)
samples = sorted({n.split("#")[0] for n in off})
m = np.memmap(mask, np.uint64, "r"); assert len(m) == total
borders = np.array(sorted(off.values()), np.int64)
iv = collections.defaultdict(list)
for l in open(bed):
    k, s, e = l.split("\t"); q, sample = k.rsplit("@", 1); iv[sample].append((off[q] + int(s), off[q] + int(e)))
assert set(iv) == set(samples), "a sample is missing"
n = 0
for i, s in enumerate(samples):
    on = np.zeros(total + 2, np.int8); on[1:-1] = (m >> np.uint64(i)) & np.uint64(1)
    d = np.diff(on); a, b = np.flatnonzero(d == 1), np.flatnonzero(d == -1)
    cut = borders[on[borders + 1].astype(bool) & (on[borders] == 1)]   # runs that cross from one sequence to the next
    got = np.column_stack((np.sort(np.concatenate((a, cut))), np.sort(np.concatenate((b, cut)))))
    want = np.array(sorted(iv[s]), np.int64)
    if not np.array_equal(got, want): sys.exit(f"sample {s}: {len(got)} intervals in the mask, {len(want)} from bedtools")
    n += len(got)
print(f"control: {len(samples)} samples, {n} intervals, mask and bedtools equal", file=sys.stderr)
