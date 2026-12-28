#!/usr/bin/env python3
"""The four builds of SPOA of 21-spoa.sh: how often a build returns an alignment below its own best score, and how far the identity and the Jaccard
similarity of its common alignment are from ksw2 on every pair of sequences. Version plain must repeat the counts of impg in every pair.
Usage: 21-spoa.py WORKDIR SCRATCH; writes WORKDIR/tables/b.spoa.sequences.tsv, b.spoa.tsv, b.spoa.classes.tsv, b.spoa.alone.tsv and b.spoa.alone.pairs.tsv"""
import collections, sys, numpy as np
W, L = sys.argv[1:3]; X = np.load(f"{L}/pairs.npy"); C = {c: i for i, c in enumerate(open(f"{L}/pairs.cols").read().split())}; c = lambda n: X[:, C[n]]; O = f"{L}/spoa"; V = ("plain", "native", "new", "fixed")
regions = [l.split()[3] for s in ("genes", "windows") for l in open(f"{W}/bed/{s}.bed")]; R = c("region").astype(int); K = np.load(f"{L}/classes.npz"); N = collections.defaultdict(dict)
for l in open(f"{L}/names.tsv"): r, i, n = l.rstrip("\n").split("\t"); N[r][int(i)] = "#".join(n.split("#")[:2])
M = "msa_eq msa_x msa_split msa_gaps msa_gapbp msa_run20".split(); at = [1, 2, 3, 4, 5, 6, 7, 8, 9, 26]  # columns of pairs.cpp after the region
gc = lambda m, x, g: m / np.maximum(m + x + g, 1); bp = c("len_i") + c("len_j"); jac = lambda m, t=bp: m / (t - m); best = gc(c("af_eq"), c("af_x"), c("af_gaps")), jac(c("af_eq")), jac(c("af_run20"))
sel = {"genes": R < 5, "windows": R > 4, **{regions[t]: R == t for t in range(5)}}; score, count = {}, {}
for v in V:
    P, S = [], []
    for t in np.unique(R):
        P += [[int(x) for i, x in enumerate(l.rstrip("\n").split("\t")) if i in at] for l in open(f"{O}/{regions[t]}.{v}.pairs")]; S += [[t, *map(int, l.split("\t")[2:])] for l in open(f"{O}/{regions[t]}.{v}.score")]
    P = np.array(P); score[v] = np.array(S)
    if len(P) != len(X) or (P[:, :4] != X[:, [C[n] for n in ("i", "j", "len_i", "len_j")]]).any(): raise SystemExit(f"{v}: other pairs")
    count[v] = dict(zip(M, P[:, 4:].T))
if any((count["plain"][m] != c(m)).any() for m in M): raise SystemExit("the build plain does not repeat the counts of impg")
with open(f"{W}/tables/b.spoa.sequences.tsv", "w") as f:
    print("regions", "build", "aligned_sequences", "below_best_score", "above_best_score", "median_loss", "largest_loss", "regions_with_a_loss", "regions_n", sep="\t", file=f)
    for s, m in list(sel.items())[:2]:
        for v in V: z = score[v][np.isin(score[v][:, 0], np.unique(R[m]))]; d = z[:, 1] - z[:, 2]; print(s, v, len(z), int((d > 0).sum()), int((d < 0).sum()), int(np.median(d[d > 0])) if (d > 0).any() else 0, d.max(), len(np.unique(z[d > 0, 0])), len(np.unique(z[:, 0])), sep="\t", file=f)
def rank(z): u, i, n = np.unique(z, return_inverse=True, return_counts=True); return (np.cumsum(n) - (n - 1) / 2)[i]
Y = {v: {"identity_as_printed": (gc(z["msa_eq"], z["msa_x"], z["msa_split"]), best[0]), "identity_gap_runs_once": (gc(z["msa_eq"], z["msa_x"], z["msa_gaps"]), best[0]), "jaccard": (jac(z["msa_eq"]), best[1]), "jaccard_run20": (jac(z["msa_run20"]), best[2])} for v, z in count.items()}
with open(f"{W}/tables/b.spoa.tsv", "w") as f:
    print("regions", "build", "measure", "against", "pairs", "median", "median_of_the_other", "mean_difference", "min", "max", "median_abs", "above_0.001", "above_0.01", "above_0.05", "above_0.1", "lower_by_0.1", "higher_by_0.1", "pearson", "spearman", sep="\t", file=f)
    for s, m in sel.items():
        for v in V:
            for n, (a, b) in Y[v].items():
                for o, y in (("ksw2", b), ("plain", Y["plain"][n][0])):
                    if o == v: continue
                    p, q = a[m], y[m]; d = p - q; u = np.abs(d); print(s, v, n, o, len(p), *(f"{x:.6f}" for x in (np.median(p), np.median(q), d.mean(), d.min(), d.max(), np.median(u))), *(int((u > t).sum()) for t in (.001, .01, .05, .1)), int((d < -.1).sum()), int((d > .1).sum()), f"{np.corrcoef(p, q)[0, 1]:.5f}", f"{np.corrcoef(rank(p), rank(q))[0, 1]:.5f}", sep="\t", file=f)
with open(f"{W}/tables/b.spoa.classes.tsv", "w") as f:  # pairs above 0.01 from ksw2, by the feature of the pair
    H = [(v, n) for v in V for n in ("identity_as_printed", "identity_gap_runs_once")]; print("regions", "class", "pairs", *(f"{v}_{n}" for v, n in H), sep="\t", file=f)
    for s, m in list(sel.items())[:2]:
        for k in K.files: z = m & K[k]; print(s, k, int(z.sum()), *(int((np.abs(Y[v][n][0] - Y[v][n][1])[z] > .01).sum()) for v, n in H), sep="\t", file=f)
lo = {regions[R[i]]: i for i in np.r_[0, np.flatnonzero(np.diff(R)) + 1]}; D = collections.defaultdict(list)
with open(f"{W}/tables/b.spoa.alone.pairs.tsv", "w") as f:  # S288C and one other sequence alone
    print("region", "haplotype", "ksw2_score", *(f"{v}_{x}" for v in V for x in ("best", "returned", "identity", "jaccard")), "ksw2_identity", "ksw2_jaccard", sep="\t", file=f)
    for l in open(f"{O}/pair.list"):
        r, h = l.split()[-2:]; n = N[r]; x, y = sorted(next(i for i, z in n.items() if z == k) for k in ("S288C#0", h)); t = lo[r] + x * len(n) - x * (x + 1) // 2 + y - x - 1; assert (X[t, C["i"]], X[t, C["j"]]) == (x, y); o = {}
        for q in open(f"{O}/pair/{r}.{h}.pairs"): k, *z = q.rstrip("\n").split("\t"); _, _, v, a, b = k.split(); z = [int(i) for i in z]; o[v] = int(a), int(b), z[4] / max(z[4] + z[5] + z[7], 1), z[4] / (z[2] + z[3] - z[4])
        k = c("af_score")[t], best[0][t], best[1][t]; D["windows" if r[0] == "w" else "genes"].append([[*o[v], *k] for v in V]); print(r, h, int(k[0]), *(y if isinstance(y, int) else f"{y:.7f}" for v in V for y in o[v]), f"{k[1]:.7f}", f"{k[2]:.7f}", sep="\t", file=f)
with open(f"{W}/tables/b.spoa.alone.tsv", "w") as f:
    print("regions", "build", "pairs", "best_score_equals_ksw2", "returned_below_best", "median_loss", "largest_loss", "identity_above_0.001_from_ksw2", "identity_above_0.01", "identity_largest", "jaccard_above_0.001", "jaccard_above_0.01", "jaccard_largest", sep="\t", file=f)
    for s, z in D.items():
        for i, v in enumerate(V):
            a = np.array(z)[:, i]; d = a[:, 0] - a[:, 1]; e, j = np.abs(a[:, 2] - a[:, 5]), np.abs(a[:, 3] - a[:, 6])
            print(s, v, len(a), int((a[:, 0] == a[:, 4]).sum()), int((d > 0).sum()), int(np.median(d[d > 0])) if (d > 0).any() else 0, int(d.max()), *(x for g in (e, j) for x in (int((g > .001).sum()), int((g > .01).sum()), f"{g.max():.7f}")), sep="\t", file=f)
