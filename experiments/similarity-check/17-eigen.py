#!/usr/bin/env python3
"""Which eigenvector does each axis hold? Axes of impg --pca and of the eigensolver alone (eigen/, one program per nalgebra version) against numpy, on
the distances that impg prints. An axis is wrong when more than half of its squared length lies outside the eigenvectors of numpy whose
eigenvalue is within 1% of its own (or within 1e-7 of the largest). Axes with an eigenvalue below 1e-6 of the largest are counted apart.
Usage: 17-eigen.py WORKDIR SCRATCH EIGEN-VERSION ...; writes WORKDIR/tables/c.eigen.tsv (counts) and c.eigen.axes.tsv (every wrong axis)"""
import collections, subprocess, sys, numpy as np
W, L, *EXE = sys.argv[1:]; K = 10; S = {}
def rows(p):
    with open(p) as f:
        h = f.readline().rstrip("\n").split("\t")
        for l in f: yield dict(zip(h, l.rstrip("\n").split("\t")))
text = []
for s in ("genes", "windows"):
    for l in open(f"{W}/bed/{s}.bed"):
        r = l.split()[3]; t = list(rows(f"{L}/impg/{r}/hap")); g = sorted({x["group.a"] for x in t}, key=str.encode); ix = {x: i for i, x in enumerate(g)}; n = len(g)
        if n < 2: continue
        D = np.ones((n, n))
        for x in t: D[ix[x["group.a"]], ix[x["group.b"]]] = 1 - float(x["jaccard.similarity"])
        np.fill_diagonal(D, 0); C = np.eye(n) - 1 / n; w, V = np.linalg.eigh(-.5 * C @ (D * D) @ C); o = np.argsort(-w); P = np.zeros((K, n))
        for x in rows(f"{L}/impg/{r}/pca10"): P[int(x["PC.rank"]) - 1, ix[x["group"]]] = float(x["PC.value"])
        S[r] = (s, w[o], V[:, o], {"impg": list(P[:min(K, n - 1)])}); text.append(f"{r}\t{n}\t" + " ".join(f"{x:.7f}" for x in D.ravel()))
for exe in EXE:
    for l in subprocess.run([exe], input="\n".join(text) + "\n", capture_output=True, text=True, check=True).stdout.splitlines():
        r, m, i, v = l.split("\t"); S[r][3].setdefault(exe.rsplit("-", 1)[1] + "_" + m, []).append(np.array(v.split(), float))
N = collections.Counter(); out = open(f"{W}/tables/c.eigen.axes.tsv", "w"); print("solver", "region", "haplotypes", "axis", "squared_length", "eigenvalue_numpy", "eigenvector_held", "eigenvalue_of_that_vector", "share", sep="\t", file=out)
for r, (s, w, V, M) in S.items():
    for m, A in M.items():
        for i, p in enumerate(A):
            e = p @ p
            if e == 0: continue
            small = e < 1e-6 * w[0]; u = (V.T @ p) ** 2 / e; wrong = u[np.abs(w - e) <= max(.01 * e, 1e-7 * w[0])].sum() < .5; N[m, s, "small" if small else "axes"] += 1
            if wrong and not small:
                j = u.argmax(); N[m, s, "wrong"] += 1; N[m, s, "negative"] += w[j] < 0; N[m, s, "first2"] += i < 2; N[m, s, "regions", r] = 1
                print(m, r, len(w), i + 1, f"{e:.4g}", f"{w[i]:.4g}", j + 1, f"{w[j]:.4g}", f"{u[j]:.3f}", sep="\t", file=out)
with open(f"{W}/tables/c.eigen.tsv", "w") as f:
    print("solver", "regions", "axes", "wrong", "wrong_axis_1_or_2", "wrong_with_vector_of_a_negative_eigenvalue", "regions_with_a_wrong_axis", "axes_below_1e-6_of_the_largest", sep="\t", file=f)
    for m in ["impg"] + [f"{e.rsplit('-', 1)[1]}_{x}" for e in EXE for x in ("f32_returned", "f32_vBv", "f64_returned", "f64_vBv")]:
        for s in ("genes", "windows"): print(m, s, *(N[m, s, k] for k in ("axes", "wrong", "first2", "negative")), sum(k[:3] == (m, s, "regions") for k in N if len(k) == 4), N[m, s, "small"], sep="\t", file=f)
