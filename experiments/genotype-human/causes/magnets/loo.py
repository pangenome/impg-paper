# SYNG, every region with a magnet: is the magnet predicted by the OTHER people of the region? For every person we replace the reads of every scored syncmer and pair with (reads over expected reads, all other people that carry it) x (expected reads of this person), and with the mean reads per depth of the other people without it. Then we call the pair again.
# control: the same ratios shuffled among the features of the region. loo.py JOBS -> loo.tsv (one row per wrong haplotype on a magnet), printed sums
import sys, collections, time, numpy as np
from concurrent.futures import ProcessPoolExecutor
from magsyng import *
def job4(a):
    t, c, regs = a; W = walks(t, c, set(regs)); rows, best = allrows(); Q = sorted({q for q, r in rows[t]["SYNG"] if r in set(regs)}); D = {q: counts(t, c, q, set(regs)) for q in Q}; o = []; S = []
    for r in regs:
        z = Case(t, r, W[r], {q: D[q][r] for q in Q if r in D[q]}); R = z.R; g = np.random.default_rng(5); n = len(R.keys); num = np.zeros(n); den = np.zeros(n); bn = np.zeros(n); bd = np.zeros(n); E = {}
        for q, v in z.P.items():
            if None in v["rf"] or None in v["cl"]: continue
            ex, T2, dn, de = z.expected(v); d = np.where(R.isn, dn, de); E[q] = (ex, T2, d); m = T2 > 0; num += np.where(m, v["x"], 0); den += ex; bn += np.where(m, 0, v["x"]); bd += np.where(m, 0, d)
        cid = lambda i: z.ids[z.c2f[i]] if z.c2f[i] >= 0 else base(R.names[i][0]); pr = {}
        for q, (ex, T2, d) in E.items():
            x = z.P[q]["x"]; m = T2 > 0; dn2 = den - ex; rho = np.where(dn2 > 0, (num - np.where(m, x, 0)) / np.maximum(dn2, 1e-9), 1.); b2 = bd - np.where(m, 0, d); bg = np.where(b2 > 0, (bn - np.where(m, 0, x)) / np.maximum(b2, 1e-9), 0.); s = g.permutation(n); y = []
            for ro, b in ((rho, bg), (rho[s], bg[s])): p, T = R.call(np.where(m, ro * ex, b * d), z.W0); y.append((set() if p is None else {cid(i) for i in p}, p is not None and z.nright(p, z.P[q]) >= z.P[q]["target"]))
            pr[q] = y
        for k, L in magnets(t, r).items():
            for q, i, tr in L:
                if q in pr: o.append((t, r, k, q, int(k in pr[q][0][0]), int(not pr[q][0][1]), int(k in pr[q][1][0]), int(not pr[q][1][1])))
                else: o.append((t, r, k, q, "", "", "", ""))
        rg = [q for q in pr if not z.P[q]["bad"]]; S.append((t, r, len(rg), sum(pr[q][0][1] for q in rg), sum(pr[q][1][1] for q in rg)))
    return o, S
if __name__ == "__main__":
    t0 = time.time(); J = collections.defaultdict(list)
    for t, p, r in WR:
        if magnets(t, r): J[t, r.split("_")[0]].append(r)
    A = [(t, c, v[i:i + 4]) for (t, c), v in J.items() for i in range(0, len(v), 4)]; O = []; SS = []
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        for o, s in ex.map(job4, A): O += o; SS += s
    f = open("loo.tsv", "w"); print("test", "region", "magnet", "person", "others_predict_this_magnet", "others_predict_a_wrong_call", "shuffled_predict_this_magnet", "shuffled_predict_a_wrong_call", sep="\t", file=f); [print(*y, sep="\t", file=f) for y in O]
    for t in (*SIX, "all"):
        h = [y for y in O if t in (y[0], "all")]; k = [y for y in h if y[4] != ""]; s = [y for y in SS if t in (y[0], "all")]
        print(t, "wrong haplotypes on magnets", len(h), "with a true pair among the candidates", len(k), "| others predict the same magnet", sum(y[4] for y in k), "a wrong call", sum(y[5] for y in k), "| shuffled ratios predict the magnet", sum(y[6] for y in k), "a wrong call", sum(y[7] for y in k), "| right people", sum(y[2] for y in s), "others predict a right call", sum(y[3] for y in s), "shuffled", sum(y[4] for y in s))
    print("done", round(time.time() - t0), "s")
