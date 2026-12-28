#!/usr/bin/env python3
"""How many of the homologs that an exact shared k-mer proves (kmers.cpp, no aligner) are in each count, and how many samples share a k-mer at the bases of each class.
One line per count, place, class of the count and class by k-mers: bases, (base, sample) pairs with a shared k-mer, those that the count has, all pairs of the count (own sample left out),
then the same three numbers of pairs for S. cerevisiae bases and samples only.
Usage: kmers.py FASTA.fai SPECIES.tsv DEPTH_DIR MASK_DIR PLACES.bed K SET... > kmers.tsv   (paper and nomerge are the rows of impg depth)"""
import sys, collections
import numpy as np
fai, species, depth, M, places, k, sets = *sys.argv[1:7], sys.argv[7:]
off, total = {}, 0
for l in open(fai): n, x = l.split("\t")[:2]; off[n] = total, total + int(x); total += int(x)
samples = sorted({n.split("#")[0] for n in off}); own = np.zeros(total, np.uint64); P = ["other"]; loc = np.zeros(total, np.uint8)
for n, (a, b) in off.items(): own[a:b] = 1 << samples.index(n.split("#")[0])
cer = np.uint64(sum(1 << i for i in {samples.index(l.split("#")[0]) for l in open(species) if "cerevisiae" in l}))
for l in open(places):
    n, s, e, p = l.rstrip("\n").split("\t")
    if p not in P: P.append(p)
    loc[off[n][0] + int(s):off[n][0] + int(e)] = P.index(p)
def rows(prefix):   # the samples of the row that reports each base
    m = np.zeros(total, np.uint64); f = open(f"{depth}/{prefix}.depth.tsv"); bit = [1 << samples.index(x) for x in next(f).rstrip("\n").split("\t")[3:]]
    for l in f:
        c = [(x, b) for x, b in zip(l.rstrip("\n").split("\t")[3:], bit) if x != "NA"]; v = np.uint64(sum(b for _, b in c))
        for x, _ in c: n, r = x.rsplit(":", 1); s, e = map(int, r.split("-")); m[off[n][0] + s:off[n][0] + e] |= v
    assert m.all(); return m
C = ("47", "24-46", "5-23", "1-4"); cls = lambda d: np.where(d == 47, 0, np.where(d > 23, 1, np.where(d > 4, 2, 3)))
K = np.memmap(f"{M}/k{k}.mask", np.uint64, "r", shape=(total,)); step = 1 << 24
print("k", "count", "place", "class", "class_by_kmers", "bp", "kmer_pairs", "kmer_pairs_in_the_count", "pairs_of_the_count", "Sc_kmer_pairs", "Sc_kmer_pairs_in_the_count", "Sc_pairs_of_the_count", sep="\t")
for s in sets:
    m = rows(s) if s in ("paper", "nomerge") else np.memmap(f"{M}/{s}.mask", np.uint64, "r", shape=(total,)); t = np.zeros((7, len(P) * 16))
    for a in range(0, total, step):
        o = own[a:a + step]; x = np.asarray(m[a:a + step]) | o; y = np.asarray(K[a:a + step]) | o; nx, ny = np.bitwise_count(x), np.bitwise_count(y)
        code = loc[a:a + step].astype(np.int64) * 16 + cls(nx) * 4 + cls(ny)
        z = cer * ((o & cer) != 0) & ~o
        for i, w in enumerate((None, ny - 1, np.bitwise_count(x & y) - 1, nx - 1, *(np.bitwise_count(v & z) for v in (y, x & y, x)))): t[i] += np.bincount(code, w, minlength=len(P) * 16)
    assert t[0].sum() == total
    for c in range(len(P) * 16):
        if t[0, c]: print(k, s, P[c // 16], C[c // 4 % 4], C[c % 4], *(int(v) for v in t[:, c]), sep="\t")
    print(s, "done", file=sys.stderr, flush=True)
