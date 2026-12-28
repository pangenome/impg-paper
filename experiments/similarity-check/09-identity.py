#!/usr/bin/env python3
"""Test B, step 2: estimated.identity of impg against the identities of edlib and ksw2 on every pair of sequences, the four terms of the
difference, and the classes of pairs where they differ. Usage: 09-identity.py WORKDIR SCRATCH"""
import sys, time, numpy as np
W, L = sys.argv[1:3]; X = np.load(f"{L}/pairs.npy"); C = {c: i for i, c in enumerate(open(f"{L}/pairs.cols").read().split())}; c = lambda n: X[:, C[n]]
log = lambda m: print(time.strftime("[%F %T %Z]"), m, file=sys.stderr, flush=True)
regions = [l.split() for s in ("genes", "windows") for l in open(f"{W}/bed/{s}.bed")]; names = {}
for l in open(f"{L}/names.tsv"): r, i, n = l.rstrip("\n").split("\t"); names[r, int(i)] = n
gc = lambda m, x, g: m / np.maximum(m + x + g, 1); jac = lambda m: m / (c("len_i") + c("len_j") - m)
E = c("identity"); R = c("region").astype(int); gene = R < 5
Es, Em, Ea, Ee = gc(c("msa_eq"), c("msa_x"), c("msa_split")), gc(c("msa_eq"), c("msa_x"), c("msa_gaps")), gc(c("af_eq"), c("af_x"), c("af_gaps")), gc(c("ed_eq"), c("ed_x"), c("ed_gaps"))
Ie, Ia, Ne = gc(c("ed_eq"), c("ed_x"), c("ed_gapbp")), gc(c("af_eq"), c("af_x"), c("af_gapbp")), 1 - c("ed") / np.maximum(c("len_i"), c("len_j"))
D = {"impg-edlib_columns": E - Ie, "impg-ksw2_gapcomp": E - Ea, "impg-edlib_gapcomp": E - Ee, "1_split_gaps": Es - Em, "2_multiple_alignment": Em - Ea, "3_indel_length": Ea - Ia, "4_unit_cost": Ia - Ie,
     "jaccard-ksw2_jaccard": c("jaccard") - jac(c("af_eq")), "jaccard-edlib_jaccard": c("jaccard") - jac(c("ed_eq")),
     **{f"jaccard_run{n}-ksw2_jaccard_run{n}": jac(c(f"msa_run{n}")) - jac(c(f"af_run{n}")) for n in (15, 20, 30)},  # shared sequence without the chance matches
     **{f"jaccard_good{n}-ksw2_jaccard_good{n}": jac(c(f"msa_good{n}")) - jac(c(f"af_good{n}")) for n in (45, 48)}}  # the same in stretches of 64 columns, 70% and 75% matches
log(f"{len(X)} pairs, terms add up to within {np.abs(D['impg-edlib_columns'] - sum(D[k] for k in list(D)[3:7])).max():.1e}")
mis, mc, gap = c("af_x") / np.maximum(c("af_eq") + c("af_x"), 1), np.minimum(c("cov_i"), c("cov_j")) / c("region_bp"), np.maximum(c("af_longest"), c("af_end")); out = c("outgroups") > 0
F = {"outgroup": out, "diverged": ~out & (mis >= .05), "inversion": (c("inv_i") >= 100) != (c("inv_j") >= 100), "partial": mc < .99, "different_parts": c("cov_both") < .5 * np.minimum(c("cov_i"), c("cov_j")), "indel": c("af_longest") >= 50, "copies": c("sequences") > 1}
nf = sum(v.astype(int) for v in F.values()); K = {"all": nf >= 0, "none": nf == 0, **{f"{k}_only": v & (nf == 1) for k, v in F.items()}, "several": nf > 1, **{f"{k}_any": v for k, v in F.items()}, "cerevisiae": ~out, "cerevisiae_one_sequence": ~out & ~F["copies"], "paradoxus": c("species") == 1, "eubayanus_kudriavzevii": c("species") == 2, "printed": c("msa_eq") > 0}
np.savez(f"{L}/classes.npz", **K)  # for 21-spoa.py
q = [1, 5, 50, 95, 99]
with open(f"{W}/tables/b.terms.tsv", "w") as f:
    print("regions", "class", "pairs", "difference", "mean", *(f"p{x}" for x in q), "min", "max", "median_abs", "p99_abs", "above_0.001", "above_0.01", "above_0.05", "above_0.1", "higher_by_0.01", sep="\t", file=f)
    for s, m in (("genes", gene), ("windows", ~gene)):
        for k, v in K.items():
            for n, d in D.items():
                z = d[m & v]; a = np.abs(z)
                if len(z): print(s, k, len(z), n, *(f"{x:.6f}" for x in (z.mean(), *np.percentile(z, q), z.min(), z.max(), np.median(a), np.percentile(a, 99))), *(int((a > t).sum()) for t in (.001, .01, .05, .1)), int((z > .01).sum()), sep="\t", file=f)
with open(f"{W}/tables/b.score.tsv", "w") as f:  # score of the pair in the alignment of impg below the best score of the two sequences
    loss = c("af_score") - c("msa_score"); print("regions", "class", "pairs", "impg_above_ksw2", "same_score", "median_loss", "p99_loss", "max_loss", "no_shared_base", "no_shared_base_ksw2_identity_0.9_on_100bp", sep="\t", file=f); lost = (c("msa_eq") == 0) & (Ea >= .9) & (c("af_eq") >= 100)
    for s, m in (("genes", gene), ("windows", ~gene)):
        for k in ("all", "none"): v = m & K[k]; z = loss[v]; print(s, k, len(z), int((z < 0).sum()), int((z == 0).sum()), *(int(x) for x in np.percentile(z, [50, 99, 100])), int((v & (c("msa_eq") == 0)).sum()), int((v & lost).sum()), sep="\t", file=f)
    if (loss < 0).any(): raise SystemExit(f"{(loss < 0).sum()} pairs where the alignment of impg scores higher than ksw2")
def rank(z): u, i, n = np.unique(z, return_inverse=True, return_counts=True); return (np.cumsum(n) - (n - 1) / 2)[i]
def r(a, b): return np.corrcoef(a, b)[0, 1] if len(a) > 2 and a.std() > 0 and b.std() > 0 else float("nan")
I = {"edlib_columns": Ie, "edlib_longer": Ne, "ksw2_columns": Ia, "ksw2_gapcomp": Ea}
with open(f"{W}/tables/b.correlation.tsv", "w") as f:
    print("regions", "class", "pairs", "impg_column", "identity", "pearson", "spearman", "median_abs", "p99_abs", "max_abs", sep="\t", file=f)
    for s, m in (("genes", gene), ("windows", ~gene)):
        for k in ("all", "none", "cerevisiae", *(f"{k}_any" for k in F)):
            v = m & K[k]
            for h in ("jaccard", "cosine", "dice", "identity"):
                for n, y in I.items():
                    a, b = c(h)[v], y[v]; d = np.abs(a - b)
                    if len(a) > 2: print(s, k, len(a), h, n, f"{r(a, b):.5f}", f"{r(rank(a), rank(b)):.5f}", f"{np.median(d):.6f}", f"{np.percentile(d, 99):.6f}", f"{d.max():.6f}", sep="\t", file=f)
with open(f"{W}/tables/b.regions.tsv", "w") as f:
    print("region chrom start end pairs sequences median_identity median_edlib_columns median_ksw2_gapcomp pearson_ksw2_gapcomp spearman_ksw2_gapcomp spearman_edlib_columns max_abs_ksw2_gapcomp max_abs_split p99_abs_ksw2_gapcomp".replace(" ", "\t"), file=f)
    e = np.r_[0, np.flatnonzero(np.diff(R)) + 1, len(R)]
    for a, b in zip(e[:-1], e[1:]):
        s = slice(a, b); g = regions[R[a]]; d = np.abs(E[s] - Ea[s])
        print(g[3], *g[:3], b - a, int(c("rows")[a]), *(f"{x:.6f}" for x in (np.median(E[s]), np.median(Ie[s]), np.median(Ea[s]), r(E[s], Ea[s]), r(rank(E[s]), rank(Ea[s])), r(rank(E[s]), rank(Ie[s])), d.max(), np.abs(Es[s] - Em[s]).max(), np.percentile(d, 99))), sep="\t", file=f)
with open(f"{W}/tables/b.regions.summary.tsv", "w") as f:  # the columns of b.regions.tsv over the windows
    v = [l.rstrip("\n").split("\t") for l in open(f"{W}/tables/b.regions.tsv")]; print("column", "windows", "min", "p5", "median", "p95", "max", "windows_above_0.001", "windows_above_0.01", sep="\t", file=f)
    for i, h in enumerate(v[0]):
        if i < 4: continue
        x = np.array([float(r[i]) for r in v[1:] if r[0].startswith("w")]); x = x[~np.isnan(x)]
        if len(x): print(h, len(x), *(f"{y:.6f}" for y in np.percentile(x, [0, 5, 50, 95, 100])), int((x > .001).sum()), int((x > .01).sum()), sep="\t", file=f)
with open(f"{W}/tables/b.largest.tsv", "w") as f:
    print("difference", "value", "region", "a", "b", "length_a", "length_b", "impg_identity", "impg_jaccard", "split_gaps_joined", "ksw2_gapcomp", "edlib_columns", "impg_gaps", "impg_gaps_joined", "ksw2_gaps", "ksw2_internal_gap", "ksw2_end_gap", "inverted_a", "inverted_b", "features", sep="\t", file=f)
    for n, d in D.items():
        for s, m in (("genes", gene), ("windows", ~gene)):
            ix = np.flatnonzero(m)
            for t, label in [(t, n) for t in ix[np.argsort(-np.abs(d[ix]))[:10]]] + [(t, n + "_highest") for t in ix[np.argsort(-d[ix])[:5]] if n == "impg-ksw2_gapcomp"] + [(t, n + "_printed") for t in ix[np.argsort(-np.abs(d[ix]) * K["printed"][ix])[:5]] if n == "impg-ksw2_gapcomp"]:
                g = regions[R[t]][3]; v = lambda x: int(c(x)[t]); print(label, f"{d[t]:.6f}", g, names[g, v("i")], names[g, v("j")], v("len_i"), v("len_j"), *(f"{x[t]:.6f}" for x in (E, c("jaccard"), Em, Ea, Ie)), v("msa_split"), v("msa_gaps"), v("af_gaps"), v("af_longest"), v("af_end"), v("inv_i"), v("inv_j"), ",".join(k for k, x in F.items() if x[t]) or "none", sep="\t", file=f)
with open(f"{W}/tables/b.chance.tsv", "w") as f:  # the ksw2 identity of the pairs that differ: sequences that share nothing reach 0.62 to 0.66 (unrelated.tsv)
    print("regions", "selection", "pairs", "in_regions", "ksw2_below_0.7", "ksw2_0.7_to_0.9", "ksw2_from_0.9", "with_an_outgroup", "share_under_half_of_the_smaller_coverage", "impg_has_fewer_mismatches_and_more_gap_bases", sep="\t", file=f); J, J2, J3, J4, G = (D[k] for k in ("jaccard-ksw2_jaccard", "jaccard_run20-ksw2_jaccard_run20", "jaccard_good45-ksw2_jaccard_good45", "jaccard_good48-ksw2_jaccard_good48", "impg-ksw2_gapcomp"))
    for s, m in (("genes", gene), ("windows", ~gene)):
        for n, v in (("all", J < 9), ("jaccard_lower_by_0.1", J < -.1), ("jaccard_run20_lower_by_0.1", J2 < -.1), ("jaccard_run20_higher_by_0.1", J2 > .1), ("jaccard_good45_lower_by_0.1", J3 < -.1), ("jaccard_good45_higher_by_0.1", J3 > .1), ("jaccard_good48_lower_by_0.1", J4 < -.1), ("good45_and_run20_lower", (J3 < -.1) & (J2 < -.1)), ("ksw2_jaccard_run20_below_0.1", jac(c("af_run20")) < .1), ("ksw2_jaccard_good45_below_0.1", jac(c("af_good45")) < .1), ("identity_lower_by_0.01", G < -.01), ("identity_higher_by_0.01", G > .01)):
            z = m & v; e = Ea[z]; print(s, n, len(e), len(np.unique(R[z])), int((e < .7).sum()), int(((e >= .7) & (e < .9)).sum()), int((e >= .9).sum()), int(out[z].sum()), int(F["different_parts"][z].sum()), int(((c("msa_x") < c("af_x")) & (c("msa_gapbp") > c("af_gapbp")))[z].sum()), sep="\t", file=f)
with open(f"{W}/tables/b.examples.tsv", "w") as f:  # the pairs that README.md names
    k = "len_i len_j msa_eq msa_x msa_split msa_gaps msa_longest af_eq af_x af_gaps af_longest af_end ed".split(); print("region", "a", "b", *k, "impg_identity", "gap_runs_once", "ksw2_gapcomp", "impg_jaccard", "ksw2_jaccard", sep="\t", file=f); short = {g[3]: t for t, g in enumerate(regions)}
    for g, a, b in (("CUP1", "S288C#0", "DBVPG6044#0"), ("w724", "AIG#0", "BHH#0"), ("w724", "AIG#0", "CIC#2"), ("w193", "AFI#0", "BGP_1a#0"), ("w193", "AFI#0", "CR85#0"), ("ASP3", "CIC#2", "CLL#2")):
        for t in np.flatnonzero(R == short[g]):
            n = [names[g, int(X[t, C[z]])] for z in "ij"]
            if {"#".join(z.split("#")[:2]) for z in n} == {a, b}: print(g, *n, *(int(c(z)[t]) for z in k), *(f"{z[t]:.7f}" for z in (E, Em, Ea, c("jaccard"), jac(c("af_eq")))), sep="\t", file=f)
# which term makes the difference from the ksw2 gap-compressed identity, on the pairs above each threshold
with open(f"{W}/tables/b.causes.tsv", "w") as f:
    print("regions", "threshold", "class", "pairs_of_class", "above", "split_is_larger", "alignment_is_larger", "above_gap_runs_once", sep="\t", file=f)
    for s, m in (("genes", gene), ("windows", ~gene), *((regions[t][3], R == t) for t in range(5))):
        for t in (.001, .005, .01, .05):
            for k, v in K.items():
                w = m & v & (np.abs(E - Ea) > t); a, b = np.abs(D["1_split_gaps"][w]), np.abs(D["2_multiple_alignment"][w])
                print(s, t, k, int((m & v).sum()), int(w.sum()), int((a > b).sum()), int((a <= b).sum()), int((m & v & (np.abs(D["2_multiple_alignment"]) > t)).sum()), sep="\t", file=f)
with open(f"{W}/tables/b.choices.tsv", "w") as f:  # the class of pairs without a feature under other thresholds
    print("regions", "partial_below", "indel_from", "diverged_from", "pairs_without_feature", "median_abs", "p99_abs", "max_abs", "above_0.001", "above_0.01", sep="\t", file=f)
    for s, m in (("genes", gene), ("windows", ~gene)):
        for x in (.9, .95, .99):
            for y in (50, 100, 500):
                for z in (.02, .05, 1.01):
                    v = m & ~out & ~F["inversion"] & ~F["different_parts"] & ~F["copies"] & (mc >= x) & (c("af_longest") < y) & (mis < z); a = np.abs(E - Ea)[v]
                    if len(a): print(s, x, y, z if z < 1 else "none", len(a), *(f"{t:.6f}" for t in (np.median(a), np.percentile(a, 99), a.max())), int((a > .001).sum()), int((a > .01).sum()), sep="\t", file=f)
def bins(name, key, edges, v, classes, d):  # the difference d by the size of v
    with open(f"{W}/tables/{name}.tsv", "w") as f:
        print("regions", "class", f"{key}_from", f"{key}_below", "pairs", "median_abs", "p99_abs", "max_abs", "above_0.01", "above_0.05", "above_0.1", "above_0.5", "split_is_larger_above_0.01", "split_above_0.01", sep="\t", file=f)
        for s, m in (("genes", gene), ("windows", ~gene)):
            for k, w in classes.items():
                for lo, hi in zip(edges[:-1], edges[1:]):
                    q = m & w & (v >= lo) & (v < hi); a = np.abs(d[q]); z = q & (np.abs(d) > .01)
                    if len(a): print(s, k, lo, hi, len(a), *(f"{t:.6f}" for t in (np.median(a), np.percentile(a, 99), a.max())), *(int((a > t).sum()) for t in (.01, .05, .1, .5)), int((np.abs(D["1_split_gaps"]) > np.abs(D["2_multiple_alignment"]))[z].sum()), int((np.abs(D["1_split_gaps"][q]) > .01).sum()), sep="\t", file=f)
bins("b.gaps", "largest_gap", [0, 10, 50, 100, 200, 300, 400, 500, 1000, 10**9], gap, {"all": nf >= 0, "indel_or_none": nf - F["indel"] == 0}, D["impg-ksw2_gapcomp"])
longer = np.maximum(c("len_i"), c("len_j")); top = np.zeros(len(regions)); np.maximum.at(top, R, longer)  # the longest homolog of the region against the longer one of the pair
bins("b.longer", "longest_homolog_ratio", [1, 1.05, 1.25, 1.5, 2, 3, 10**9], top[R] / longer, {"all": nf >= 0}, D["jaccard_run20-ksw2_jaccard_run20"])
with open(f"{L}/alone.windows.list", "w") as f:  # for 15-alone.sh: window pairs of S288C and a haplotype, one sequence each, more than 0.01 from ksw2
    for t in np.flatnonzero(~gene & ~F["copies"] & (np.abs(E - Ea) > .01)):
        g = regions[R[t]][3]; h = ["#".join(names[g, int(c0)].split("#")[:2]) for c0 in X[t, [C["i"], C["j"]]]]
        if "S288C#0" in h: print(g, h[h[0] == "S288C#0"], file=f)
with open(f"{W}/tables/b.curves.tsv", "w") as f:  # share of the pairs of the windows that differ by more than a threshold, for the figure
    print("difference", "class", "pairs", "threshold", "share", sep="\t", file=f)
    for n, d in (("identity_as_printed", E - Ea), ("identity_gap_runs_once", Em - Ea), ("jaccard", D["jaccard-ksw2_jaccard"]), ("jaccard_run20", D["jaccard_run20-ksw2_jaccard_run20"])):
        for k in ("all", "none"):
            z = np.sort(np.abs(d[~gene & K[k]]))
            for t in np.logspace(-6, 0, 61): print(n, k, len(z), f"{t:.3g}", f"{1 - np.searchsorted(z, t, 'right') / max(len(z), 1):.6f}", sep="\t", file=f)
log("end")
