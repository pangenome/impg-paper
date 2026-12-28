# ties of tiewhy.py that stay wrong without the mask and with expected reads: is the difference only in nodes with weight 0 (every path has them, in different copies)? Same call with equal weights
import csv, collections, sys, numpy as np
from concurrent.futures import ProcessPoolExecutor
from g2 import *
def job(a):
    t, p, r, Q = a; z = CaseG(t, p, r); W1, U = z.setw(z.w1), z.setw(np.ones(len(z.nd))); o = collections.Counter()
    for q in Q:
        v = z.P[q]; T2 = z.M[v["rf"][0]] + z.M[v["rf"][1]]; c, T = z.call(T2, W1); P = z.M[c[0]] + z.M[c[1]]; d = P != T2; o["people"] += 1; o["right with equal weights"] += bool(z.right(T2, v, U)[0]); o["same nodes, other pairing of the two sequences"] += not d.any(); o["differ only in nodes that every path has"] += d.any() and not (d & (z.w1 > 0)).any(); o["other"] += (d & (z.w1 > 0)).any()
    return (t, p), o
if __name__ == "__main__":
    J = collections.defaultdict(list); C = collections.defaultdict(collections.Counter)
    for x in csv.DictReader(open("tiewhy.tsv"), delimiter="\t"):
        if x["right_without_mask_expected_reads"] == "0": J[x["test"], x["program"], x["region"]].append(x["person"])
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        for k, o in ex.map(job, [(*k, v) for k, v in J.items()]): C[k].update(o)
    for k in C: print(*k, dict(C[k]))
