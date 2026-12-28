#!/usr/bin/env python3
"""b.vector.tsv: impg similarity of the vector build against the PORTABLE build and against SPOA alone with vector instructions, every pair of sequences.
b.rule.tsv: how many pairs stand more than 0.01 from ksw2 among the pairs with a printed Jaccard similarity of at least T, a rule that needs only the output of impg.
Usage: 27-vector.py WORKDIR SCRATCH"""
import csv, collections, multiprocessing, sys, numpy as np
W, L = sys.argv[1:3]; X = np.load(f"{L}/pairs.npy"); C = {k: i for i, k in enumerate(open(f"{L}/pairs.cols").read().split())}; c = lambda n: X[:, C[n]]; gc = lambda m, x, g: m / np.maximum(m + x + g, 1)
G = [l.split() for s in ("genes", "windows") for l in open(f"{W}/bed/{s}.bed")]; ID = [g[3] for g in G]; N = collections.defaultdict(list); R = c("region").astype(int)
for l in open(f"{L}/names.tsv"): r, i, n = l.rstrip("\n").split("\t"); N[r].append(n)
def one(r):  # intersection, Jaccard and identity of the vector build, then intersection and identity of SPOA alone
    with open(f"{L}/vector/{r}.ind") as f: h = f.readline().rstrip("\n").split("\t"); ix = [h.index(x) for x in ("group.a", "group.b", "intersection", "jaccard.similarity", "estimated.identity")]; T = {(v[ix[0]], v[ix[1]]): [float(v[i]) for i in ix[2:]] for v in (l.rstrip("\n").split("\t") for l in f)}
    P = [[int(x) for x in l.split("\t")[1:8]] for l in open(f"{L}/spoa/{r}.native.pairs")]; return [[*T.get((N[r][p[0]], N[r][p[1]]), (0, 0, 0)), p[4], p[4] / max(sum(p[4:7]), 1)] for p in P]
with multiprocessing.Pool(24) as p: V = np.array([x for o in p.imap(one, [ID[t] for t in np.unique(R)], 4) for x in o])
if len(V) != len(X): raise SystemExit("other pairs")
E, Ek, Em = c("identity"), gc(c("af_eq"), c("af_x"), c("af_gaps")), gc(c("msa_eq"), c("msa_x"), c("msa_gaps")); w = R > 4
with open(f"{W}/tables/b.vector.tsv", "w") as f:
    print("regions", "pairs", "two_builds_above_0.001", "above_0.01", "jaccard_above_0.01", "vector_build_other_intersection_than_spoa", "vector_build_other_identity_than_spoa", "vector_build_above_0.01_from_ksw2", "median_identity_portable", "median_identity_vector", sep="\t", file=f)
    for n, m in (("genes", ~w), ("windows", w)): d = np.abs(E - V[:, 2])[m]; print(n, m.sum(), (d > .001).sum(), (d > .01).sum(), (np.abs(c("jaccard") - V[:, 1])[m] > .01).sum(), (V[:, 0] != V[:, 3])[m].sum(), (np.abs(V[:, 2] - V[:, 4])[m] > 1e-6).sum(), (np.abs(V[:, 2] - Ek)[m] > .01).sum(), f"{np.median(E[m]):.6f}", f"{np.median(V[m, 2]):.6f}", sep="\t", file=f)
even = np.isin(R, [t for t, g in enumerate(G) if g[0].split("chr")[1] in ("II", "IV", "VI", "VIII", "X", "XII", "XIV", "XVI")])
S = {"genes": ~w, "windows": w, "windows_odd_chromosomes": w & ~even, "windows_even_chromosomes": w & even, "windows_with_outgroup": w & (c("outgroups") > 0), **{ID[t]: R == t for t in range(5)}}
B = list(csv.DictReader(open(f"{W}/tables/b.haplotypes.tsv"), delimiter="\t")); b = lambda n: np.array([float(r[n]) for r in B]); gb = lambda p: gc(b(p + "_matches"), b(p + "_mismatches"), b(p + "_gaps")); wb = np.array([r["region"] not in ID[:5] for r in B])
with open(f"{W}/tables/b.rule.tsv", "w") as f:
    print("pairs_of", "build", "jaccard_from", "pairs", "all_pairs", "above_0.01", "above_0.01_gap_runs_once", "largest", sep="\t", file=f)
    def rows(n, build, m, J, E, Em, Ek):
        for t in (.5, .8, .9, .95, .98): q = m & (J >= t); print(n, build, t, q.sum(), m.sum(), (np.abs(E - Ek)[q] > .01).sum(), "NA" if Em is None else (np.abs(Em - Ek)[q] > .01).sum(), f"{np.abs(E - Ek)[q].max(initial=0):.6f}", sep="\t", file=f)
    for n, m in S.items(): rows(n, "portable", m, c("jaccard"), E, Em, Ek); rows(n, "vector", m, V[:, 1], V[:, 2], None, Ek)
    for n, m in (("haplotypes_with_several_homologs_genes", ~wb), ("haplotypes_with_several_homologs_windows", wb)): rows(n, "portable", m, b("jaccard"), b("identity"), gb("set"), gb("ksw2"))
