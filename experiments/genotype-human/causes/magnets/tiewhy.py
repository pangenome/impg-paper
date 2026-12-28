# FastGA, wfmash, COSIGT, every wrong haplotype on a magnet that is a tie (maggraph.py): does the graph tell the called pair from the true pair at all, which rule of the mask hides the difference (low complexity, or coverage of the paths outside of 1.5 interquartile ranges), and what happens in all people of the region when the masked nodes come back
# tiewhy.py JOBS HAP.tsv [HAP.tsv...] -> tiewhy.tsv (one row per haplotype), printed sums
import sys, csv, collections, time, numpy as np
from concurrent.futures import ProcessPoolExecutor
from maggraph import *
def job3(a):
    t, p, r, Q = a; z = CaseG(t, p, r); m = z.M.mean(0); q1, q3 = np.quantile(m, (.25, .75)); cov = ~((m >= q1 - 1.5 * (q3 - q1)) & (m <= q3 + 1.5 * (q3 - q1))); mk = ~z.keep; low = mk & ~cov; W1 = z.setw(z.w1); o = []; bad_cov = int((cov & z.keep).sum())
    full = hashes(z, True)
    res = {}
    for q, v in z.P.items():   # masked nodes back with their expected reads (true pair at the same depth everywhere), and with the real reads
        if None in v["rf"] or None in v["cl"]: continue
        T2 = z.M[v["rf"][0]] + z.M[v["rf"][1]]; e = bool(z.right(T2, v, W1)[0]); k0 = bool(z.right(T2, v)[0]); x = v["x"]; res[q] = (v["bad"], k0, e, "" if x is None else int(bool(z.right(x, v, W1)[0])))
    for q in Q:
        v = z.P[q]; P = z.M[v["cl"][0]] + z.M[v["cl"][1]]; T2 = z.M[v["rf"][0]] + z.M[v["rf"][1]]; d = P != T2; same = full[v["cl"]].sum() == full[v["rf"]].sum(); L, C = int((d & low).sum()), int((d & cov & mk).sum())
        o.append((t, p, r, q, "the graph gives both pairs the same nodes" if same else "low complexity" if L and not C else "coverage of the paths" if C and not L else "both rules" if L else "visible node, another right pair is tied" if (d & z.keep).any() else "edges only", L, C, int(z.ln[d & low].sum()), int(z.ln[d & cov & mk].sum()), *map(int, res[q][1:3]), res[q][3]))
    ok = [x for x in res.values() if not x[0]]; return o, (t, p, r, len(ok), sum(not x[1] for x in ok), sum(not x[2] for x in ok), sum(x[3] == 0 for x in ok), sum(x[3] != "" for x in ok), bad_cov)
if __name__ == "__main__":
    t0 = time.time(); J = collections.defaultdict(set); n = collections.Counter()
    for f in sys.argv[2:]:
        for x in csv.DictReader(open(f), delimiter="\t"):
            if x["class"] == "tie": J[x["test"], x["program"], x["region"]].add(x["person"]); n[x["test"], x["program"], x["region"], x["person"]] += 1
    F = open("tiewhy.tsv", "w"); print("test", "program", "region", "person", "haplotypes", "hidden_by", "nodes_low_complexity", "nodes_coverage", "bases_low_complexity", "bases_coverage", "right_with_mask_expected_reads", "right_without_mask_expected_reads", "right_without_mask_real_reads", sep="\t", file=F); C = collections.defaultdict(collections.Counter)
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        for o, s in ex.map(job3, [(*k, sorted(v)) for k, v in J.items()]):
            for y in o: h = n[y[:4]]; print(*y[:4], h, *y[4:], sep="\t", file=F); c = C[y[0], y[1]]; c["haplotypes"] += h; c["hidden by", y[4]] += h; c["people"] += 1; c["right with the mask, expected reads"] += y[9]; c["right without the mask, expected reads"] += y[10]; c["right without the mask, real reads"] += y[11] == 1; c["with real reads"] += y[11] != ""
            c = C[s[0], s[1]]; c["right people of the same regions"] += s[3]; c["right that become wrong: mask, expected reads"] += s[4]; c["right that become wrong: no mask, expected reads"] += s[5]; c["right that become wrong: no mask, real reads"] += s[6]; c["right with real reads"] += s[7]; c["nodes kept that my coverage rule masks"] += s[8]
    for k in sorted(C, key=lambda k: (SIX.index(k[0]), k[1])): print(*k, {" ".join(a) if isinstance(a, tuple) else a: b for a, b in C[k].items()})
    print("done", round(time.time() - t0), "s")
