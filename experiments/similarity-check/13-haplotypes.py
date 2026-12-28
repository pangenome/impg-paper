#!/usr/bin/env python3
"""Test B for haplotypes with more than one sequence (rows of --delim): the values that impg reports, the rule of the source recomputed from
the POA alignment, the shared bases of the two sets of sequences (sum over the bases of the smaller count) and ksw2 on the best assignment
of the sequences of the two haplotypes. The common alignment on the same assignment splits the last difference into the alignment and the assignment.
Usage: 13-haplotypes.py WORKDIR SCRATCH; reads tables/b.haplotypes.tsv, writes tables/b.haplotypes.summary.tsv and b.haplotypes.terms.tsv"""
import collections, csv, itertools, sys, numpy as np
W, L = sys.argv[1:3]; R = list(csv.DictReader(open(f"{W}/tables/b.haplotypes.tsv"), delimiter="\t")); genes = {l.split()[3] for l in open(f"{W}/bed/genes.bed")}
c = lambda n: np.array([float(r[n]) for r in R]); gc = lambda p: c(p + "_matches") / np.maximum(c(p + "_matches") + c(p + "_mismatches") + c(p + "_gaps"), 1)
jac = lambda m: m / (c("length_a") + c("length_b") - m); g = np.array([r["region"] in genes for r in R])
odgi = {(r, v["group.a"], v["group.b"]): int(v["intersection"]) for r in {x["region"] for x in R} for v in csv.DictReader(open(f"{L}/impg/{r}/raw.hap"), delimiter="\t")}
o = np.array([odgi.get((r["region"], r["a"], r["b"]), 0) for r in R]); print(f"shared bases of the two sets against odgi on the graph without gfaffix: {(o != c('set_matches')).sum()} of {len(R)} haplotype pairs differ", file=sys.stderr)
X = np.load(f"{L}/pairs.npy"); K = {k: i for i, k in enumerate(open(f"{L}/pairs.cols").read().split())}; G = [l.split()[3] for s in ("genes", "windows") for l in open(f"{W}/bed/{s}.bed")]; Z = X[:, 0].astype(int)
lo = {G[Z[i]]: i for i in np.r_[0, np.flatnonzero(np.diff(Z)) + 1]}; N = collections.defaultdict(lambda: collections.defaultdict(list)); n = collections.Counter()
for l in open(f"{L}/names.tsv"): r, i, h = l.rstrip("\n").split("\t"); N[r]["#".join(h.split("#")[:2])].append(int(i)); n[r] += 1
def assigned(v):  # matches, mismatches and gaps of the common alignment and of ksw2 on the pairs of sequences that ksw2 assigns
    r = v["region"]; A, B = sorted((N[r][v["a"]], N[r][v["b"]]), key=len); at = lambda i, j: lo[r] + min(i, j) * n[r] - min(i, j) * (min(i, j) + 1) // 2 + abs(i - j) - 1
    return X[[at(i, j) for i, j in zip(A, max(itertools.permutations(B, len(A)), key=lambda q: sum(X[at(i, j), K["af_eq"]] for i, j in zip(A, q))))]][:, [K[k] for k in ("msa_eq", "msa_x", "msa_gaps", "af_eq", "af_x", "af_gaps")]].sum(0)
Y = np.array([assigned(v) for v in R])
if (Y[:, 3:] != np.array([c(f"ksw2_{k}") for k in ("matches", "mismatches", "gaps")]).T).any(): raise SystemExit("another assignment than in 08-pairs-join.py")
own = Y[:, 0] / np.maximum(Y[:, :3].sum(1), 1)
D = {"identity-rule_of_source": c("identity") - gc("rule"), "jaccard-rule_of_source": c("jaccard") - jac(c("rule_matches")), "identity-shared_bases": c("identity") - gc("set"), "jaccard-shared_bases": c("jaccard") - jac(c("set_matches")),
     "identity-ksw2_assignment": c("identity") - gc("ksw2"), "shared_bases_identity-ksw2_assignment": gc("set") - gc("ksw2"), "identity-ksw2_best_pair_of_sequences": c("identity") - c("ksw2_best_pair"),
     "shared_bases_identity-same_assignment": gc("set") - own, "same_assignment-ksw2_assignment": own - gc("ksw2")}
with open(f"{W}/tables/b.haplotypes.summary.tsv", "w") as f:
    print("regions", "haplotype_pairs", "difference", "mean", "p1", "median", "p99", "min", "max", "above_0.000001", "above_0.001", "above_0.01", "above_0.05", "largest_region", "largest_a", "largest_b", sep="\t", file=f)
    for s, m in (("genes", g), ("windows", ~g)):
        for n, d in D.items():
            if not m.any(): continue
            z = d[m]; t = np.flatnonzero(m)[np.abs(z).argmax()]
            print(s, len(z), n, *(f"{x:.7f}" for x in (z.mean(), *np.percentile(z, [1, 50, 99]), z.min(), z.max())), *(int((np.abs(z) > x).sum()) for x in (1.5e-6, .001, .01, .05)), R[t]["region"], R[t]["a"], R[t]["b"], sep="\t", file=f)
        h = c("rule_matches") - c("set_matches"); print(f"{s}: {m.sum()} haplotype pairs, {(m & (h > 0)).sum()} where the rule of impg counts more matches than the two sets share, at most {h[m].max(initial=0):.0f} bp; "
              f"{(m & (c('identity') == 1)).sum()} reported at identity 1, {(m & (c('identity') == 1) & (gc('set') < 1)).sum()} of them with mismatches or gaps between the sets", file=sys.stderr)
with open(f"{W}/tables/b.haplotypes.terms.tsv", "w") as f:  # the pairs that stay above 0.01 after both corrections: which part is larger
    print("regions", "haplotype_pairs_above_0.01", "alignment_larger", "assignment_larger", "alignment_above_0.01", "assignment_above_0.01", sep="\t", file=f); a, b = np.abs(D["same_assignment-ksw2_assignment"]), np.abs(D["shared_bases_identity-same_assignment"])
    for s, m in (("genes", g), ("windows", ~g)): m = m & (np.abs(D["shared_bases_identity-ksw2_assignment"]) > .01); print(s, m.sum(), (m & (a >= b)).sum(), (m & (a < b)).sum(), (m & (a > .01)).sum(), (m & (b > .01)).sum(), sep="\t", file=f)
