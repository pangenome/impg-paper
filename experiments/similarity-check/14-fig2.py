#!/usr/bin/env python3
"""The word identity in Fig. 2. b.panel-d.tsv: every pair of haplotypes of the gene regions with the identity that impg reports, the same with
every gap run counted once and the shared bases of the two sets, and ksw2 (b.panel-d.summary.tsv: medians). b.fig2.tsv: for every haplotype against S288C, the number of panel b (matches over alignment block length of impg query
-d 0 -o paf, summed per haplotype) next to the columns of impg similarity that panel d draws, and edlib and ksw2 on the same sequences (best
sequence of the haplotype by matches). b.fig2.summary.tsv: medians of both panels.
Usage: 14-fig2.py WORKDIR SCRATCH; reads SCRATCH/fig2.REGION.paf and WORKDIR/tables/b.haplotypes.tsv"""
import collections, csv, sys, numpy as np
W, L = sys.argv[1:3]; hapl = lambda n: "#".join(n.split("#")[:2]); X = np.load(f"{L}/pairs.npy"); C = {c: i for i, c in enumerate(open(f"{L}/pairs.cols").read().split())}
names = {}; regions = [l.split()[3] for s in ("genes", "windows") for l in open(f"{W}/bed/{s}.bed")]; genes = [l.split()[3] for l in open(f"{W}/bed/genes.bed")]
for l in open(f"{L}/names.tsv"): r, i, n = l.rstrip("\n").split("\t"); names[r, int(i)] = n
count = collections.Counter((r, hapl(v)) for (r, i), v in names.items()); gc = lambda m, x, g: m / max(m + x + g, 1); J = {}
for p in X[X[:, 0] < len(genes)]:
    g = regions[int(p[0])]; a, b = sorted(hapl(names[g, int(p[i])]) for i in (1, 2))
    if count[g, a] == count[g, b] == 1: J[g, a, b] = (p[C["identity"]], *(gc(*(p[C[f"{k}_{x}"]] for x in ("eq", "x", "gaps"))) for k in ("msa", "af")))
for r in csv.DictReader(open(f"{W}/tables/b.haplotypes.tsv"), delimiter="\t"):
    if r["region"] in genes: J[r["region"], r["a"], r["b"]] = (float(r["identity"]), *(gc(*(float(r[f"{k}_{x}"]) for x in ("matches", "mismatches", "gaps"))) for k in ("set", "ksw2")))
with open(f"{W}/tables/b.panel-d.tsv", "w") as f:
    print("region", "a", "b", "identity", "identity_gap_runs_once", "ksw2_gapcomp", sep="\t", file=f)
    for k, v in sorted(J.items()): print(*k, *(f"{x:.6f}" for x in v), sep="\t", file=f)
with open(f"{W}/tables/b.panel-d.summary.tsv", "w") as f:
    print("region", "haplotype_pairs", *(f"{y}_{x}" for y in ("median", "lowest") for x in ("identity", "identity_gap_runs_once", "ksw2_gapcomp")), "median_change", "largest_change", "changed_above_0.01", "above_0.01_from_ksw2", "above_0.01_gap_runs_once", sep="\t", file=f)
    for g in genes: v = np.array([x for k, x in J.items() if k[0] == g]); d = v[:, 1] - v[:, 0]; print(g, len(v), *(f"{x:.4f}" for x in (*np.median(v, 0), *v.min(0), np.median(d), d.max())), int((d > .01).sum()), *(int((np.abs(v[:, i] - v[:, 2]) > .01).sum()) for i in (0, 1)), sep="\t", file=f)
with open(f"{W}/tables/b.fig2.tsv", "w") as f:
    print("region haplotype sequences paf_records paf_identity paf_gap_compressed impg_identity impg_identity_gap_runs_once impg_jaccard length_S288C length_haplotype edlib_columns ksw2_gapcomp".replace(" ", "\t"), file=f)
    for g in genes:
        paf = collections.defaultdict(lambda: np.zeros(4)); best = {}; n = collections.Counter(hapl(v) for (r, i), v in names.items() if r == g)
        for l in open(f"{L}/fig2.{g}.paf"): v = l.split("\t"); t = dict(x.split(":", 2)[::2] for x in v[12:]); m = int(v[9]); paf[hapl(v[0])] += [1, m, int(v[10]), m / float(t["gi"])]  # matches over gi: matches, mismatches and gap events
        for p in X[X[:, 0] == regions.index(g)]:
            a, b = names[g, int(p[1])], names[g, int(p[2])]
            if "S288C#0" in (hapl(a), hapl(b)) and hapl(a) != hapl(b):
                h = hapl(b) if hapl(a) == "S288C#0" else hapl(a)
                if h not in best or p[C["af_eq"]] > best[h][C["af_eq"]]: best[h] = p
        with open(f"{L}/impg/{g}/hap") as t:
            k = t.readline().rstrip("\n").split("\t"); H = {v["group.b"]: v for v in (dict(zip(k, l.rstrip("\n").split("\t"))) for l in t) if v["group.a"] == "S288C#0"}
        for h in sorted(H, key=lambda h: float(H[h]["estimated.identity"])):
            if h == "S288C#0": continue
            p = best[h]; q = lambda *c: sum(p[C[x]] for x in c); r, m, b, e = paf[h]; v = H[h]
            print(g, h, n[h], int(r), *(f"{x:.6f}" for x in ((m / b, m / e) if r else (float("nan"),) * 2)), v["estimated.identity"], f"{J[(g, *sorted((h, 'S288C#0')))][1]:.6f}", v["jaccard.similarity"], v["group.a.length"], v["group.b.length"],
                  f"{q('ed_eq') / q('ed_eq', 'ed_x', 'ed_gapbp'):.6f}", f"{q('af_eq') / q('af_eq', 'af_x', 'af_gaps'):.6f}", sep="\t", file=f)
with open(f"{W}/tables/b.fig2.summary.tsv", "w") as f:  # panel b against panel d, every haplotype against S288C
    v = list(csv.DictReader(open(f"{W}/tables/b.fig2.tsv"), delimiter="\t")); c = ("paf_identity", "paf_gap_compressed", "impg_identity", "impg_identity_gap_runs_once", "ksw2_gapcomp")
    print("region", "haplotypes", "with_paf", *(f"median_{x}" for x in c), "median_abs_b_minus_d", "max_abs_b_minus_d", "median_abs_both_gap_compressed", "max_abs_both_gap_compressed", sep="\t", file=f)
    for g in genes:
        z = np.array([[float(r[x]) for x in c] for r in v if r["region"] == g]); k = z[~np.isnan(z[:, 0])]; d, e = np.abs(k[:, 0] - k[:, 2]), np.abs(k[:, 1] - k[:, 3])
        print(g, len(z), len(k), *(f"{x:.6f}" for x in (*np.median(k, 0), np.median(d), d.max(), np.median(e), e.max())), sep="\t", file=f)
