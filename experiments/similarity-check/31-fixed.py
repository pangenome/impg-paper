#!/usr/bin/env python3
"""The fixed impg against the counts that do not come from impg. (1) Pairs of haplotypes with several homologs: shared bases and identity against
the shared bases of the two sets of sequences (set_* of tables/b.haplotypes.tsv). (2) Every other pair of haplotypes: the length, shared bases and
similarities of the first run (impg 46ffa18). (3) Axes 1 to 10 against numpy on the new distances, with the test for a wrong axis of 17-eigen.py.
Usage: 31-fixed.py WORKDIR SCRATCH; writes tables/fixed.tsv"""
import collections, csv, sys, numpy as np
W, L = sys.argv[1:3]; K = 10; N = collections.Counter(); ex = []
rows = lambda p: csv.DictReader(open(p), delimiter="\t")
S = collections.defaultdict(dict)
for v in rows(f"{W}/tables/b.haplotypes.tsv"): S[v["region"]][v["a"], v["b"]] = v
for s in ("genes", "windows"):
    for l in open(f"{W}/bed/{s}.bed"):
        r = l.split()[3]; T = {(v["group.a"], v["group.b"]): v for v in rows(f"{L}/fixed/out/{r}.hap")}; O = {(v["group.a"], v["group.b"]): v for v in rows(f"{L}/impg/{r}/hap")}; N[s, "regions"] += 1
        for k in S[r].keys() - T.keys(): S[r][k]["intersection"] == "0" or sys.exit(f"{r} {k} has no row"); N[s, "several homologs, no row and no shared base"] += 1
        for k, v in T.items():
            if k[0] > k[1]: continue
            q = S[r].get(k) or S[r].get(k[::-1])
            if q and k[0] != k[1]:
                m, x, g = (int(q[f"set_{c}"]) for c in ("matches", "mismatches", "gaps")); e = m / max(m + x + g, 1); same = int(v["intersection"]) == m and abs(float(v["estimated.identity"]) - e) < 2e-6
                N[s, "several homologs, pairs"] += 1; N[s, "several homologs, equal to the count"] += same; N[s, "several homologs, shared bases changed by the fix"] += v["intersection"] != q["intersection"]
                if not same and len(ex) < 10: ex.append((r, *k, v["intersection"], m, v["estimated.identity"], e))
            else:
                N[s, "one homolog, pairs"] += 1; N[s, "one homolog, same values as before"] += all(v[c] == O[k][c] for c in ("group.a.length", "group.b.length", "intersection", "jaccard.similarity", "cosine.similarity", "dice.similarity")) if k in O else 0
                N[s, "one homolog, identity lower than before"] += float(v["estimated.identity"]) < float(O[k]["estimated.identity"]) - 1e-6 if k in O else 0
        N[s, "rows only in the first run"] += len(O.keys() - T.keys()); g = sorted({k[0] for k in T}, key=str.encode); ix = {x: i for i, x in enumerate(g)}; n = len(g)
        if n < 2: continue
        D = np.ones((n, n))
        for (a, b), v in T.items(): D[ix[a], ix[b]] = 1 - float(v["jaccard.similarity"])
        np.fill_diagonal(D, 0); C = np.eye(n) - 1 / n; w, V = np.linalg.eigh(-.5 * C @ (D * D) @ C); o = np.argsort(-w); w, V = w[o], V[:, o]; P = np.zeros((K, n))
        for v in rows(f"{L}/fixed/out/{r}.pca10"): P[int(v["PC.rank"]) - 1, ix[v["group"]]] = float(v["PC.value"])
        for p in P[:min(K, n - 1)]:
            e = p @ p
            if e == 0: continue
            u = (V.T @ p) ** 2 / e; small = e < 1e-6 * w[0]; N[s, "axes below 1e-6 of the largest" if small else "axes"] += 1; N[s, "wrong axes"] += not small and u[np.abs(w - e) <= max(.01 * e, 1e-7 * w[0])].sum() < .5
with open(f"{W}/tables/fixed.tsv", "w") as f:
    for out in (f, sys.stdout): print("regions", "count", "n", sep="\t", file=out); [print(*k, v, sep="\t", file=out) for k, v in sorted(N.items())]
print("examples that differ", ex)
