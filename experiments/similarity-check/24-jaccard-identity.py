#!/usr/bin/env python3
"""Do the components of impg similarity, which come from 1 - Jaccard, show the identity? For three identities (as impg prints it, with every gap run
counted once, and of ksw2): correlation of 1 - Jaccard with 1 - identity over the pairs of haplotypes, and Procrustes correlation of the first two
axes from both distances. Usage: 24-jaccard-identity.py WORKDIR SCRATCH; reads tables/b.haplotypes.tsv, writes tables/c.jaccard-identity.tsv"""
import collections, csv, sys, numpy as np
W, L = sys.argv[1:3]; X = np.load(f"{L}/pairs.npy"); C = {c: i for i, c in enumerate(open(f"{L}/pairs.cols").read().split())}; R = X[:, 0].astype(int); M = ("printed", "gaps_once", "ksw2")
regions = [l.split()[3] for s in ("genes", "windows") for l in open(f"{W}/bed/{s}.bed")]; names = collections.defaultdict(dict); many = collections.defaultdict(dict); gc = lambda m, x, g: m / max(m + x + g, 1)
for l in open(f"{L}/names.tsv"): r, i, n = l.rstrip("\n").split("\t"); names[r][int(i)] = "#".join(n.split("#")[:2])
for r in csv.DictReader(open(f"{W}/tables/b.haplotypes.tsv"), delimiter="\t"): many[r["region"]][r["a"], r["b"]] = (float(r["identity"]), *(gc(*(float(r[f"{k}_{x}"]) for x in ("matches", "mismatches", "gaps"))) for k in ("set", "ksw2")))
def axes(D): n = len(D); c = np.eye(n) - 1 / n; w, V = np.linalg.eigh(-.5 * c @ (D * D) @ c); return V[:, :-3:-1] * np.sqrt(np.maximum(w[:-3:-1], 0))
def procrustes(A, B): d = np.linalg.norm(A) * np.linalg.norm(B); return np.linalg.svd(A.T @ B, compute_uv=False).sum() / d if d else float("nan")
S = collections.defaultdict(list)
with open(f"{W}/tables/c.jaccard-identity.tsv", "w") as f:
    print("region", "haplotypes", *(f"{k}_{m}" for m in M for k in ("correlation", "procrustes")), sep="\t", file=f)
    for t, r in enumerate(regions):
        J = {(v["group.a"], v["group.b"]): float(v["jaccard.similarity"]) for v in csv.DictReader(open(f"{L}/impg/{r}/hap"), delimiter="\t")}; h = sorted({a for a, _ in J}); k = {x: i for i, x in enumerate(h)}; c = collections.Counter(names[r].values()); E = dict(many[r])
        for p in X[R == t]:
            a, b = sorted(names[r][int(p[C[i]])] for i in "ij")
            if c[a] == c[b] == 1: E[a, b] = (p[C["identity"]], *(gc(*(p[C[f"{x}_{y}"]] for y in ("eq", "x", "gaps"))) for x in ("msa", "af")))
        if len(h) < 4: continue  # two axes need four haplotypes
        if len(E) != len(h) * (len(h) - 1) // 2: raise SystemExit(f"{r}: {len(E)} pairs of {len(h)} haplotypes")
        D = np.zeros((4, len(h), len(h))); iu = np.triu_indices(len(h), 1)
        for (a, b), v in E.items(): D[:, k[a], k[b]] = D[:, k[b], k[a]] = [1 - J.get((a, b), 0), *(1 - x for x in v)]
        A = axes(D[0]); z = [x for m in (1, 2, 3) for x in (np.corrcoef(D[0][iu], D[m][iu])[0, 1] if D[m][iu].std() and D[0][iu].std() else float("nan"), procrustes(A, axes(D[m])))]; S["genes" if t < 5 else "windows"].append(z); print(r, len(h), *(f"{x:.6f}" for x in z), sep="\t", file=f)
    for s, z in S.items(): print(f"median_{s}", len(z), *(f"{x:.6f}" for x in np.nanmedian(np.array(z), 0)), sep="\t", file=f)
