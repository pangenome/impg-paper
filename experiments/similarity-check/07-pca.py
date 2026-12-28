#!/usr/bin/env python3
"""Test C: the components of impg similarity --pca against numpy (double precision) and R cmdscale on the distances 1 - jaccard.similarity
that impg writes, up to the sign of each axis. Method of src/commands/similarity.rs: B = -1/2 C D^2 C, eigenvectors times sqrt(eigenvalue).
Usage: 07-pca.py WORKDIR SCRATCH CMDSCALE.tsv; writes WORKDIR/tables/c.regions.tsv, c.summary.tsv and c.axes.tsv, one row per axis that
differs by more than 1e-5: eigenvalue of numpy, squared length of the axis of impg, distance to the nearest other eigenvalue, and how far the
axis of impg is from an eigenvector of B (largest |B p - e p|, e the squared length of p), and the other eigenvector it holds most of"""
import collections, sys, time, numpy as np
W, L, RT = sys.argv[1:4]; K = 10
log = lambda m: print(time.strftime("[%F %T %Z]"), m, file=sys.stderr, flush=True)
def rows(p):
    with open(p) as f:
        h = f.readline().rstrip("\n").split("\t")
        for l in f: yield dict(zip(h, l.rstrip("\n").split("\t")))
def matrix(t, col, g):
    ix = {x: i for i, x in enumerate(g)}; D = np.ones((len(g), len(g)))
    for r in t: D[ix[r["group.a"]], ix[r["group.b"]]] = 1 - float(r[col])
    np.fill_diagonal(D, 0); return D
def mds(D):
    n = len(D); C = np.eye(n) - 1 / n; w, V = np.linalg.eigh(-0.5 * C @ (D * D) @ C); o = np.argsort(-w); w, V = w[o], V[:, o]
    X = np.zeros((n, K)); k = min(K, n - 1, int((w > 1e-10).sum())); X[:, :k] = V[:, :k] * np.sqrt(w[:k]); return w, X, -0.5 * C @ (D * D) @ C, V
def coords(t, g, key="PC.rank", val="PC.value"):
    ix = {x: i for i, x in enumerate(g)}; X = np.zeros((len(g), K)); n = 0
    for r in t: X[ix[r["group"]], int(r[key]) - 1] = float(r[val]); n += 1
    return X, n
def diff(A, B):  # largest coordinate difference per axis after the best sign
    s = np.where((A * B).sum(0) < 0, -1, 1); return np.abs(A * s - B).max(0)
def procrustes(A, B):  # correlation of two configurations after rotation
    A, B = A - A.mean(0), B - B.mean(0); d = np.linalg.norm(A) * np.linalg.norm(B)
    return np.linalg.svd(A.T @ B, compute_uv=False).sum() / d if d else float("nan")
R = collections.defaultdict(list)
for r in rows(RT): R[r["region"]].append(r)
out = open(f"{W}/tables/c.regions.tsv", "w"); H = "region haplotypes eigen1 eigen2 eigen3 var1 var2 negative_share d_numpy_pc1 d_numpy_pc2 d_numpy_max10 d_R_pc1 d_R_pc2 d_R_max10 min_gap10 largest_coordinate zero_axes_nonzero_in_impg mantel_jaccard_identity procrustes_jaccard_identity mantel_jaccard_length pc1_length_r".split()
print(*H, sep="\t", file=out); axes = open(f"{W}/tables/c.axes.tsv", "w"); n_ax = 0
print("regions region haplotypes axis d_numpy d_R eigenvalue_numpy squared_length_impg nearest_eigenvalue_gap residual_impg other_eigenvector_share other_eigenvalue".replace(" ", "\t"), file=axes); A = []; genes = {l.split()[3] for l in open(f"{W}/bed/genes.bed")}
for s in ("genes", "windows"):
    for l in open(f"{W}/bed/{s}.bed"):
        n = l.split()[3]; o = f"{L}/impg/{n}"; t = list(rows(f"{o}/hap")); g = sorted({r["group.a"] for r in t}, key=str.encode); D = matrix(t, "jaccard.similarity", g); ln = {r["group.a"]: float(r["group.a.length"]) for r in t}; ln = np.array([ln[x] for x in g])
        w, X, B, U = mds(D); P, m = coords(rows(f"{o}/pca10"), g); k = min(K, len(g) - 1)
        if m != (len(g) * k if len(g) > 1 else 0): raise SystemExit(f"{n}: {m} rows of impg --pca for {len(g)} haplotypes and {k} axes")
        Y, _ = coords(R[n], g, "rank", "value"); dn, dr = diff(X, P), diff(Y, P); pos = w[w > 1e-10].sum(); E = matrix(t, "estimated.identity", g); wi, XI, *_ = mds(E); iu = np.triu_indices(len(g), 1)
        cor = lambda a, b: np.corrcoef(a, b)[0, 1] if len(a) > 2 and a.std() > 1e-12 and b.std() > 1e-12 else float("nan"); c = cor(D[iu], E[iu]); z = np.pad(w, (0, 12))
        v = [n, len(g), z[0], z[1], z[2], z[0] / pos if pos else 0, z[1] / pos if pos else 0, -w[w < 0].sum() / np.abs(w).sum() if np.abs(w).sum() else 0, dn[0], dn[1], dn.max(), dr[0], dr[1], dr.max(),
             min((z[i] - z[i + 1] for i in range(k)), default=0), np.abs(X).max(), int(((np.abs(X).max(0) == 0) & (np.abs(P).max(0) > 0)).sum()), c, procrustes(X[:, :2], XI[:, :2]), cor(D[iu], (1 - np.minimum.outer(ln, ln) / np.maximum.outer(ln, ln))[iu]), abs(cor(X[:, 0], ln))]
        print(*(f"{x:.6g}" if isinstance(x, float) else x for x in v), sep="\t", file=out); A.append((s, *v)); n_ax += k; e = (P * P).sum(0); q = np.abs(B @ P - P * e).max(0)
        for i in range(k):
            if max(dn[i], dr[i]) > 1e-5:  # with the eigenvector of numpy that the axis of impg holds most of besides its own
                u = U.T @ P[:, i] / np.sqrt(e[i]) if e[i] else np.zeros(len(g)); u[i] = 0; j = np.abs(u).argmax()
                print(s, n, len(g), i + 1, *(f"{x:.3g}" for x in (dn[i], dr[i], w[i], e[i], np.abs(np.delete(w, i) - w[i]).min(), q[i], abs(u[j]), w[j])), sep="\t", file=axes)
        if s == "genes":  # the command of the paper (2 axes) and --distances
            Q, q = coords(rows(f"{o}/pca"), g); d = {(r["group.a"], r["group.b"]): float(r["jaccard.distance"]) for r in rows(f"{o}/dist")}
            log(f"{n}: pca rows {q}, largest difference from the first 2 of 10 axes {diff(Q[:, :2], P[:, :2]).max():.1e}; --distances against 1 - similarity {max(abs(d[r['group.a'], r['group.b']] - 1 + float(r['jaccard.similarity'])) for r in t):.1e} on {len(t)} rows")
with open(f"{W}/tables/c.summary.tsv", "w") as f:
    print("regions", "value", "n", "min", "p1", "median", "p99", "max", sep="\t", file=f)
    for s in ("genes", "windows"):
        for i, h in enumerate(H[1:], 2):
            x = np.array([a[i] for a in A if a[0] == s], float); x = x[~np.isnan(x)]
            print(s, h, len(x), *(f"{v:.6g}" for v in np.percentile(x, [0, 1, 50, 99, 100])), sep="\t", file=f)
axes.close(); a = [l.split("\t") for l in open(f"{W}/tables/c.axes.tsv")][1:]
log(f"end: {len(A)} regions, {n_ax} axes, {len(a)} differ by more than 1e-5, {sum(int(x[3]) < 3 for x in a)} of them axis 1 or 2, {sum(float(x[6]) < 1e-6 for x in a)} with an eigenvalue below 1e-6, largest residual {max((float(x[9]) for x in a), default=0):.1e}")
