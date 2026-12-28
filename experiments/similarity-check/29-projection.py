#!/usr/bin/env python3
"""Homologs from projection.cpp (first to last aligned base of every alignment that touches the region, and the region itself), joined when they are at most 25 kb apart on
one sequence, against the homologs of impg query -d 25k. Usage: 29-projection.py WORKDIR SCRATCH; writes WORKDIR/tables/b.projection.tsv"""
import collections, sys, numpy as np
W, L = sys.argv[1:3]; reg = [l.split() for s in ("genes", "windows") for l in open(f"{W}/bed/{s}.bed")]; hapl = lambda n: "#".join(n.split("#")[:2]); H, M, T = (collections.defaultdict(list) for _ in range(3))
for l in open(f"{L}/projection.tsv"): r, c, a, b, *_ = l.split(); H[r, c].append((int(a), int(b)))
for c, a, b, r in reg: H[r, c].append((int(a), int(b)))
for k, v in H.items():
    for a, b in sorted(v):
        if M[k] and a <= M[k][-1][1] + 25000: M[k][-1][1] = max(M[k][-1][1], b)
        else: M[k].append([a, b])
for s in ("genes", "windows"):
    for l in open(f"{W}/bed/{s}.d25k.bed"): f = l.rstrip("\n").split("\t"); T[f[3], f[0]].append([int(f[1]), int(f[2])])
def count(D):
    n = collections.defaultdict(collections.Counter)
    for (r, c), v in D.items(): n[r][hapl(c)] += len(v)
    return n
a, b = count(T), count(M); d = [max(abs(x - y) for x, y in zip(p, q)) for k in T if len(T[k]) == len(M[k]) for p, q in zip(sorted(T[k]), M[k])]; d = np.array(d)
with open(f"{W}/tables/b.projection.tsv", "w") as f:
    for k, v in (("homologs_of_impg", sum(map(len, T.values()))), ("homologs_of_the_projection", sum(map(len, M.values()))), ("regions", len(reg)), ("regions_with_the_same_number_per_haplotype", sum(a[g[3]] == b[g[3]] for g in reg)),
                 ("matched", len(d)), ("same_ends", (d == 0).sum()), ("ends_within_1_bp", (d <= 1).sum()), ("ends_within_10_bp", (d <= 10).sum()), ("largest_difference_bp", d.max())): print(k, v, sep="\t", file=f)
