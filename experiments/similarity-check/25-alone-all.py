#!/usr/bin/env python3
"""Pairs of 25-alone-all.sh. list: writes SCRATCH/alone.all/REGION.list and the commands for sched.py. table: how many of the pairs still differ from
ksw2 when SPOA aligns the two sequences alone, by the feature of the pair, and how many of the pairs that lose shared sequence still do.
fixedlist, fixedtable: the pairs whose identity still differs, alone in SPOA with the corrected traceback. goodlist, goodtable: the pairs that lose shared sequence in stretches
of 70%. Usage: 25-alone-all.py WORKDIR SCRATCH list|table|fixedlist|fixedtable|goodlist|goodtable"""
import csv, sys, numpy as np
W, L, what = sys.argv[1:4]; O = f"{L}/alone.all"; X = np.load(f"{L}/pairs.npy"); C = {c: i for i, c in enumerate(open(f"{L}/pairs.cols").read().split())}; c = lambda n: X[:, C[n]]
regions = [l.split()[3] for s in ("genes", "windows") for l in open(f"{W}/bed/{s}.bed")]; R = c("region").astype(int); gc = lambda m, x, g: m / np.maximum(m + x + g, 1); best = gc(c("af_eq"), c("af_x"), c("af_gaps"))
jac = lambda m: m / (c("len_i") + c("len_j") - m)
id1, lost = np.abs(gc(c("msa_eq"), c("msa_x"), c("msa_gaps")) - best) > .01, jac(c("msa_run20")) < jac(c("af_run20")) - .1; far = id1 | lost; T = np.unique(R[far])
if what[:4] == "good":
    lost = jac(c("msa_good45")) < jac(c("af_good45")) - .1; T = np.unique(R[lost])
    if what == "goodlist":
        for t in T: k = lost & (R == t); np.savetxt(f"{O}/{regions[t]}.good.list", X[k][:, [C["i"], C["j"]]], "%d"); print(f"{(c('len_i') * c('len_j'))[k].max() * 20 * 1.1 / 1e9 + .3:.2f}\t{W}/bin/spoa-new {O}/{regions[t]}.good.list < {L}/impg/{regions[t]}/maf > {O}/{regions[t]}.good.pairs")
        sys.exit()
    Y = np.concatenate([np.loadtxt(f"{O}/{regions[t]}.good.pairs", ndmin=2) for t in T]); Z = X[lost]
    if len(Y) != len(Z) or (Y[:, :4] != Z[:, [C[n] for n in ("i", "j", "len_i", "len_j")]]).any(): raise SystemExit("other pairs")
    j = Y[:, 10] / (Y[:, 2] + Y[:, 3] - Y[:, 10]) - jac(c("af_good45"))[lost]; e = (Y[:, 6:9] == Z[:, [C[n] for n in ("af_eq", "af_x", "af_gaps")]]).all(1); print(f"{e.sum()} pairs with the counts of ksw2, {(Y[e, 10] == Z[e, C['af_good45']]).sum()} of them with the same matches in stretches", file=sys.stderr)
    with open(f"{W}/tables/b.alone.good.tsv", "w") as f:
        print("regions", "pairs_lower_by_0.1", "alone_lower_by_0.1", "alone_lower_by_0.01", "alone_median_difference", "alone_lowest", sep="\t", file=f)
        for s, m in (("genes", R < 5), ("windows", R > 4)): z = j[m[lost]]; print(s, len(z), int((z < -.1).sum()), int((z < -.01).sum()), f"{np.median(z):.7f}", f"{z.min():.7f}", sep="\t", file=f)
    sys.exit()
if what == "list":
    for t in T:
        k = far & (R == t); np.savetxt(f"{O}/{regions[t]}.list", X[k][:, [C["i"], C["j"]]], "%d")
        print(f"{(c('len_i') * c('len_j'))[k].max() * 20 * 1.1 / 1e9 + .3:.2f}\t{W}/bin/spoa-new {O}/{regions[t]}.list < {L}/impg/{regions[t]}/maf > {O}/{regions[t]}.pairs")
    print(f"{far.sum()} pairs in {len(T)} regions, {id1.sum()} by the identity, {lost.sum()} by the Jaccard similarity", file=sys.stderr); sys.exit()
Y = np.concatenate([np.loadtxt(f"{O}/{regions[t]}.pairs", ndmin=2) for t in T]); Z = X[far]; K = np.load(f"{L}/classes.npz")
if len(Y) != len(Z) or (Y[:, :4] != Z[:, [C[n] for n in ("i", "j", "len_i", "len_j")]]).any(): raise SystemExit("other pairs")
d = np.abs(gc(*Y[:, 6:9].T) - best[far]); id1, lost = id1[far], lost[far]; bp = Y[:, 2] + Y[:, 3]; j = Y[:, 9] / (bp - Y[:, 9]) - jac(c("af_run20"))[far]; low = Y[:, 4] - Y[:, 5]; same = Y[:, 4] == Z[:, C["af_score"]]
if what == "fixedlist":
    for t in np.unique(R[far][id1 & (d > .01)]): k = id1 & (d > .01) & (R[far] == t); np.savetxt(f"{O}/{regions[t]}.fixed.list", Y[k][:, :2], "%d"); print(f"{(Y[k][:, 2] * Y[k][:, 3]).max() * 20 * 1.1 / 1e9 + .3:.2f}\t{W}/bin/spoa-fixed {O}/{regions[t]}.fixed.list < {L}/impg/{regions[t]}/maf > {O}/{regions[t]}.fixed.pairs")
    sys.exit()
if what == "fixedtable":
    k = id1 & (d > .01); T = np.unique(R[far][k]); F = np.concatenate([np.loadtxt(f"{O}/{regions[t]}.fixed.pairs", ndmin=2) for t in T])
    if len(F) != k.sum() or (F[:, :4] != Y[k][:, :4]).any(): raise SystemExit("other pairs in the corrected SPOA")
    e = np.abs(gc(*F[:, 6:9].T) - best[far][k]); g = R[far][k] < 5
    with open(f"{W}/tables/b.alone.fixed.tsv", "w") as f:
        print("regions", "pairs_above_0.01_alone", "returned_below_best_before", "returned_best_score", "best_score_equals_ksw2", "within_0.01_with_the_correction", "still_above_0.01", "largest", sep="\t", file=f)
        for s, m in (("genes", g), ("windows", ~g), ("all", g | ~g)): print(s, m.sum(), (low[k][m] > 0).sum(), (F[m, 4] == F[m, 5]).sum(), (F[m, 4] == Z[k][m][:, C["af_score"]]).sum(), (e[m] <= .01).sum(), (e[m] > .01).sum(), f"{e[m].max(initial=0):.7f}", sep="\t", file=f)
    sys.exit()
print("largest difference", d.max(), "in", regions[int(Z[d.argmax(), 0])], Y[d.argmax()], file=sys.stderr)
with open(f"{W}/tables/b.alone.all.tsv", "w") as f:
    print("regions", "class", "pairs", "above_0.001", "above_0.01", "median", "largest", "best_score_equals_ksw2", "returned_below_best", "above_0.01_and_below_best", "largest_loss", sep="\t", file=f)
    for s, m in (("genes", R < 5), ("windows", R > 4)):
        for k in K.files:
            z = (m & K[k])[far] & id1
            if z.any(): print(s, k, int(z.sum()), *(int((d[z] > t).sum()) for t in (.001, .01)), f"{np.median(d[z]):.7f}", f"{d[z].max():.7f}", int(same[z].sum()), int((low[z] > 0).sum()), int(((d[z] > .01) & (low[z] > 0)).sum()), int(low[z].max()), sep="\t", file=f)
with open(f"{W}/tables/b.alone.all.jaccard.tsv", "w") as f:  # exact runs of 20 bp
    print("regions", "pairs_lower_by_0.1", "alone_lower_by_0.1", "alone_lower_by_0.01", "alone_median_difference", "alone_lowest", sep="\t", file=f)
    for s, m in (("genes", R < 5), ("windows", R > 4)): z = j[m[far] & lost]; print(s, len(z), int((z < -.1).sum()), int((z < -.01).sum()), f"{np.median(z):.7f}", f"{z.min():.7f}", sep="\t", file=f)
P, N, n, bad = {(regions[int(a)], int(i), int(j)): y for a, i, j, y in zip(Z[:, 0], Y[:, 0], Y[:, 1], Y)}, {}, 0, 0  # control: the pairs that the build of impg aligned too
for l in open(f"{L}/names.tsv"): r, i, h = l.rstrip("\n").split("\t"); N[r, "#".join(h.split("#")[:2])] = int(i)
for v in csv.DictReader(open(f"{W}/tables/b.spoa.alone.pairs.tsv"), delimiter="\t"):
    y = P.get((v["region"], *sorted((N[v["region"], "S288C#0"], N[v["region"], v["haplotype"]]))))
    if y is not None: n += 1; bad += (int(v["plain_best"]), int(v["plain_returned"]), v["plain_identity"]) != (y[4], y[5], f"{gc(*y[6:9]):.7f}")
print(f"{n} pairs also aligned with the build of impg, {bad} with another score or identity", file=sys.stderr)
