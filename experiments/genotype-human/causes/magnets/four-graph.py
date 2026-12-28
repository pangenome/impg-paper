# FastGA, wfmash and COSIGT on the four regions: is the call rebuilt from the nodes, is the wrong call a tie with a right pair, what do the masked nodes do. four-graph.py [REGION names]
import sys, collections, statistics as st, numpy as np
import os
from concurrent.futures import ProcessPoolExecutor
from g2 import *
R4 = {"PKN3": "chr9_128702503_128720916", "DRD4": "chr11_627187_643988", "ORC6": "chr16_46689018_46699019", "GCSH": "chr16_81081641_81096825"}
def one(a):
    g, t, p = a; z = CaseG(t, p, R4[g]); o = collections.Counter(); P = {q: v for q, v in z.P.items() if v["x"] is not None}; var = (z.M != z.M[0]).any(0); o["people"] = len(z.P); o["with reads per node"] = len(P); vec = collections.defaultdict(list)
    for i in range(len(z.names)): vec[(z.M[i] * (z.w > 0)).tobytes()].append(i)
    first = {i: min(v, key=lambda j: z.names[j]) for v in vec.values() for i in v}; ts = []; W1 = z.setw(z.w1)
    for q, v in P.items():
        b = v["bad"]; k = "wrong" if b else "right"; o[k] += 1; c, T = z.call(v["x"]); o[k, "called pair rebuilt"] += c is not None and sorted(c) == sorted(v["cl"]); o[k, "called pair among the tied best"] += tuple(sorted(v["cl"])) in {tuple(sorted(x)) for x in T}
        rt = [z.nright(x, v) >= v["target"] for x in T]; o[k, "a right pair is tied with the call"] += any(rt); o[k, "a wrong pair is tied with the call"] += not all(rt); ts.append(len({tuple(sorted((z.ids[z.c2f[i]], z.ids[z.c2f[j]]))) for i, j in T})); e, T2, d = z.expected(v)
        n = [1 for i in v["cl"] if first[i] == i]; o[k, "called haplotypes that are the first name of their group"] += len(n)
        for name, x, W in (("no mask", v["x"], W1), ("no mask, masked nodes with expected reads", np.where(z.keep, v["x"], e), W1), ("masked, all nodes with expected reads", e, z.W0)): r = z.right(x, v, W)[0]; o[k, name, "right"] += bool(r)
    return g, t, p, dict(paths=len(z.names), distinct_seq=len({z.ids[i] for i in z.c2f if i >= 0}), nodes=len(z.nd), variable=int(var.sum()), variable_kept=int((var & z.keep).sum()), variable_bp=int(z.ln[var].sum()), variable_kept_bp=int(z.ln[var & z.keep].sum()), groups=len(vec), tied_sequence_pairs_median=st.median(ts) if ts else None), o
if __name__ == "__main__":
    G = sys.argv[1:] or list(R4); J = [(g, t, p) for g in G for t in ("cmrg-hprc", "cmrg-hgsvc", "cmrg-new") for p in ("FastGA", "wfmash", "COSIGT")]
    with ProcessPoolExecutor(int(os.environ["J"])) as x:
        for g, t, p, i, o in x.map(one, J):
            print("==", g, t, p, i); w, r = o["wrong"], o["right"]; print("   people", o["people"], "with reads", o["with reads per node"], "wrong", w, "right", r)
            for k in ("called pair rebuilt", "called pair among the tied best", "a right pair is tied with the call", "a wrong pair is tied with the call", "called haplotypes that are the first name of their group"): print("     ", k, "| wrong", o["wrong", k], "right", o["right", k])
            for k in ("no mask", "no mask, masked nodes with expected reads", "masked, all nodes with expected reads"): print("      counterfactual:", k, "| wrong that become right", o["wrong", k, "right"], "of", w, "| right that become wrong", r - o["right", k, "right"], "of", r)
