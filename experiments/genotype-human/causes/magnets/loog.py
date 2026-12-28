# FastGA, wfmash, COSIGT, every region with a magnet: is the magnet predicted by the OTHER people of the region? As loo.py, on the nodes of the graph
# loog.py JOBS OUT PROGRAMS HAP.tsv -> OUT.tsv (one row per wrong haplotype on a magnet), printed sums, ties and the rest apart
import sys, csv, collections, time, numpy as np
from concurrent.futures import ProcessPoolExecutor
from maggraph import *
def job5(a):
    t, p, r, Q = a; z = CaseG(t, p, r); g = np.random.default_rng(5); n = len(z.nd); num = np.zeros(n); den = np.zeros(n); bn = np.zeros(n); bd = 0.; bdn = np.zeros(n); E = {}; o = []
    for q, v in z.P.items():
        if None in v["rf"] or None in v["cl"] or v["x"] is None: continue
        ex, T2, d = z.expected(v); E[q] = (ex, T2, d); m = T2 > 0; num += np.where(m, v["x"], 0); den += ex; bn += np.where(m, 0, v["x"]); bdn += np.where(m, 0, d)
    cid = lambda i: z.ids[z.c2f[i]] if z.c2f[i] >= 0 else -1; pr = {}
    for q, (ex, T2, d) in E.items():
        x = z.P[q]["x"]; m = T2 > 0; dn2 = den - ex; rho = np.where(dn2 > 1e-9, (num - np.where(m, x, 0)) / np.maximum(dn2, 1e-9), 1.); b2 = bdn - np.where(m, 0, d); bg = np.where(b2 > 1e-9, (bn - np.where(m, 0, x)) / np.maximum(b2, 1e-9), 0.); s = g.permutation(n); y = []
        for ro, b in ((rho, bg), (rho[s], bg[s])): c, T = z.call(np.where(m, ro * ex, b * d)); y.append((set() if c is None else {cid(i) for i in c}, c is not None and z.nright(c, z.P[q]) >= z.P[q]["target"]))
        pr[q] = y
    for q, k, c in Q:
        if q in pr: o.append((t, p, r, k, q, c, int(k in pr[q][0][0]), int(not pr[q][0][1]), int(k in pr[q][1][0]), int(not pr[q][1][1])))
        else: o.append((t, p, r, k, q, c, "", "", "", ""))
    rg = [q for q in pr if not z.P[q]["bad"]]; return o, (t, p, r, len(rg), sum(pr[q][0][1] for q in rg), sum(pr[q][1][1] for q in rg), any(c != "tie" for _, _, c in Q))
if __name__ == "__main__":
    t0 = time.time(); J = collections.defaultdict(list); pg = sys.argv[3].split(",")
    for f in sys.argv[4:]:
        for x in csv.DictReader(open(f), delimiter="\t"):
            if x["program"] in pg: J[x["test"], x["program"], x["region"]].append((x["person"], int(x["magnet"]) if x["magnet"].isdigit() else x["magnet"], x["class"]))
    O = []; S = []
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        for o, s in ex.map(job5, [(*k, v) for k, v in J.items()]): O += o; S.append(s)
    F = open(sys.argv[2] + ".tsv", "w"); print("test", "program", "region", "magnet", "person", "class", "others_predict_this_magnet", "others_predict_a_wrong_call", "shuffled_predict_this_magnet", "shuffled_predict_a_wrong_call", sep="\t", file=F); [print(*y, sep="\t", file=F) for y in O]
    for p in pg:
        for t in (*SIX, "all"):
            for nm_, f in (("ties", lambda c: c == "tie"), ("not ties", lambda c: c != "tie")):
                k = [y for y in O if y[1] == p and t in (y[0], "all") and f(y[5]) and y[6] != ""]; s = [y for y in S if y[1] == p and t in (y[0], "all") and (nm_ == "ties" or y[6])]
                if k: print(p, t, nm_, "wrong haplotypes on magnets", len(k), "| others predict the same magnet", sum(y[6] for y in k), "a wrong call", sum(y[7] for y in k), "| shuffled ratios predict the magnet", sum(y[8] for y in k), "a wrong call", sum(y[9] for y in k), "| right people of these regions", sum(y[3] for y in s), "others predict a right call", sum(y[4] for y in s), "shuffled", sum(y[5] for y in s))
    print("done", round(time.time() - t0), "s")
