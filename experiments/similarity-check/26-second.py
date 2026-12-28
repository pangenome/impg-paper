#!/usr/bin/env python3
"""WFA2-lib against ksw2 on every pair of sequences: the best scores, the identities of the two best alignments, and the number of pairs whose identity in impg
differs by more than 0.01 from either. The counts of the common alignment by the two programs (second.cpp, pairs.cpp) must be the same. Usage: 26-second.py WORKDIR SCRATCH; writes tables/b.second.tsv and b.second.counts.tsv"""
import sys, numpy as np
W, L = sys.argv[1:3]; X = np.load(f"{L}/pairs.npy"); C = {k: i for i, k in enumerate(open(f"{L}/pairs.cols").read().split())}; c = lambda n: X[:, C[n]]
H = {k: i for i, k in enumerate(open(f"{L}/second/rev.cols").read().split())}; Y = np.fromfile(f"{L}/second/rev.i32", np.int32).reshape(-1, len(H)); s = lambda n: Y[:, H[n]].astype(float)
if len(X) != len(Y) or any((s(a) != c(b)).any() for a, b in (("region", "region"), ("i", "i"), ("j", "j"))): raise SystemExit("other pairs")
gc = lambda m, x, g: m / np.maximum(m + x + g, 1); bp = c("len_i") + c("len_j"); jac = lambda m: m / (bp - m); w = c("region") > 4; K = np.load(f"{L}/classes.npz")
E, Em, Ek, Ew = c("identity"), gc(c("msa_eq"), c("msa_x"), c("msa_gaps")), gc(c("af_eq"), c("af_x"), c("af_gaps")), gc(s("w_M"), s("w_X"), s("w_g")); far = lambda a, b, m, t=.01: int((np.abs(a - b)[m] > t).sum())
with open(f"{W}/tables/b.second.counts.tsv", "w") as f:
    print("count", "pairs", "different", sep="\t", file=f)
    for a, b in (("la", "len_i"), ("lb", "len_j"), ("m_M", "msa_eq"), ("m_X", "msa_x"), ("m_g", "msa_gaps"), ("m_split", "msa_split"), ("m_G", "msa_gapbp"), ("m_run20", "msa_run20"), ("m_good45", "msa_good45"), ("m_good48", "msa_good48"), ("e_dist", "ed")): print(b, len(X), int((s(a) != c(b)).sum()), sep="\t", file=f)
    print("best_score_of_wfa2_and_ksw2", len(X), int((bp - s("w_pen") != c("af_score")).sum()), sep="\t", file=f)
with open(f"{W}/tables/b.second.tsv", "w") as f:
    print("regions", "class", "pairs", "two_best_alignments_above_0.001", "above_0.005", "above_0.01", "largest", "printed_above_0.01_ksw2", "printed_above_0.01_wfa2", "gap_runs_once_above_0.01_ksw2", "gap_runs_once_above_0.01_wfa2", "jaccard_good45_lower_by_0.1_ksw2", "jaccard_good45_lower_by_0.1_wfa2", "jaccard_run20_lower_by_0.1_ksw2", "jaccard_run20_lower_by_0.1_wfa2", sep="\t", file=f)
    for n, m in (("genes", ~w), ("windows", w)):
        for k in ("all", "printed", "none", "cerevisiae", "paradoxus", "eubayanus_kudriavzevii", "partial_any", "indel_any"):
            v = m & K[k]; low = [int((jac(c(f"msa_{r}")) - jac(z))[v].__lt__(-.1).sum()) for r in ("good45", "run20") for z in (c(f"af_{r}"), s(f"w_{r}"))]
            print(n, k, int(v.sum()), *(far(Ek, Ew, v, t) for t in (.001, .005, .01)), f"{np.abs(Ek - Ew)[v].max():.6f}", far(E, Ek, v), far(E, Ew, v), far(Em, Ek, v), far(Em, Ew, v), *low, sep="\t", file=f)
