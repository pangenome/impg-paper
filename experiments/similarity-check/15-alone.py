#!/usr/bin/env python3
"""Rows of 15-alone.sh against the same pair among the 48 haplotypes and against ksw2 (best pair of sequences when a haplotype has several).
Usage: 15-alone.py WORKDIR SCRATCH; writes WORKDIR/tables/b.alone.tsv and b.alone.summary.tsv"""
import collections, sys, numpy as np
W, L = sys.argv[1:3]; X = np.load(f"{L}/pairs.npy", mmap_mode="r"); C = {c: i for i, c in enumerate(open(f"{L}/pairs.cols").read().split())}
regions = [l.split()[3] for s in ("genes", "windows") for l in open(f"{W}/bed/{s}.bed")]; N = collections.defaultdict(lambda: collections.defaultdict(list))
for l in open(f"{L}/names.tsv"): r, i, n = l.rstrip("\n").split("\t"); N[r]["#".join(n.split("#")[:2])].append(int(i))
R = np.asarray(X[:, 0]).astype(int); lo = {regions[r]: i for i, r in zip(np.r_[0, np.flatnonzero(np.diff(R)) + 1], R[np.r_[0, np.flatnonzero(np.diff(R)) + 1]])}; n = {r: sum(map(len, h.values())) for r, h in N.items()}
def row(p, h):
    with open(p) as f:
        k = f.readline().rstrip("\n").split("\t"); v = [dict(zip(k, l.rstrip("\n").split("\t"))) for l in f]; v = [x for x in v if x["group.a"] == "S288C#0" and x["group.b"] == h]
    return [float(v[0][c]) for c in ("group.a.length", "group.b.length", "jaccard.similarity", "estimated.identity")] if v else [0, 0, 0, 0]
D = collections.defaultdict(list)
with open(f"{W}/tables/b.alone.tsv", "w") as f:
    print("region haplotype sequences length_S288C length_haplotype identity_all_48 identity_alone identity_ksw2 jaccard_all_48 jaccard_alone jaccard_ksw2 lengths_equal".replace(" ", "\t"), file=f)
    for s in (f"{L}/alone/genes.list", f"{L}/alone.windows.list"):
        for l in open(s):
            r, h = l.split(); a, b = row(f"{L}/impg/{r}/hap", h), row(f"{L}/alone/{r}.{h}.tsv", h); A, B = N[r]["S288C#0"], N[r][h]; m = n[r]; t = []
            for i in A:
                for j in B: x, y = min(i, j), max(i, j); p = X[lo[r] + x * m - x * (x + 1) // 2 + y - x - 1]; assert (p[1], p[2]) == (x, y); t.append(p)
            p = max(t, key=lambda p: p[C["af_eq"]] / max(p[C["len_i"]] + p[C["len_j"]] - p[C["af_eq"]], 1)); e = p[C["af_eq"]]; q = (e / (e + p[C["af_x"]] + p[C["af_gaps"]]), e / (p[C["len_i"]] + p[C["len_j"]] - e)); one = len(A) == len(B) == 1
            D["windows" if r[0] == "w" else "genes", "one_each" if one else "several"].append((a[3], b[3], q[0], a[2], b[2], q[1], a[:2] == b[:2]))
            print(r, h, len(A) * len(B), int(a[0]), int(a[1]), *(f"{x:.7f}" for x in (a[3], b[3], q[0], a[2], b[2], q[1])), int(a[:2] == b[:2]), sep="\t", file=f)
with open(f"{W}/tables/b.alone.summary.tsv", "w") as f:
    print("regions", "sequences", "pairs", "lengths_equal", "measure", "run", "median_abs_from_ksw2", "p99_abs", "max_abs", "above_0.001", "above_0.01", "above_0.05", sep="\t", file=f)
    for k, v in D.items():
        v = np.array(v, float)
        for m, o in (("identity", 0), ("jaccard", 3)):
            for g, i in (("all_48", 0), ("alone", 1)): d = np.abs(v[:, o + i] - v[:, o + 2]); print(*k, len(v), int(v[:, 6].sum()), m, g, f"{np.median(d):.7f}", f"{np.percentile(d, 99):.7f}", f"{d.max():.7f}", *(int((d > t).sum()) for t in (.001, .01, .05)), sep="\t", file=f)
