# FastGA, wfmash, COSIGT, every magnet of every test (perm.py): is the wrong pair tied with a right pair (equal scored nodes and edges, the first name wins), or do the reads per node push it over the true pair? Nodes only for the reads. COSIGT: reads per node only where cosrun.sh ran
# maggraph.py JOBS OUT PROGRAMS [REGION...] -> OUT.hap.tsv, OUT.mag.tsv
import sys, collections, pickle, time, numpy as np
from concurrent.futures import ProcessPoolExecutor
from g2 import *
ALLW = pickle.load(open(D0 + "why-magnets/wrong.pkl", "rb"))
def magnets(t, p, r):
    ids = good(PANEL.get(t, t))[r][2]; g = collections.defaultdict(list)
    for s, i, tr in ALLW.get((t, p, r), []): g[ids[i] if isinstance(i, int) else i].append((s, i, tr))
    if os.environ.get("ALLWRONG"): return {"all": [x for v in g.values() for x in v]} if g else {}   # every wrong haplotype of the region as one group
    return {k: v for k, v in g.items() if len({x[0] for x in v}) >= 3}
R64 = lambda n: np.random.default_rng(7).integers(1, 2 ** 64 - 1, n, dtype=np.uint64)
def hashes(z, full=False):   # one random 64-bit number per scored feature, sum over every path modulo 2^64: equal sums = equal scored features (full: all features, no mask). FastGA and wfmash with the edges, as in maskall.py
    if z.prog == "COSIGT": M = z.M if full else z.M[:, z.keep]; return (M.astype(np.uint64) * R64(M.shape[1])).sum(1)
    V, keep, wt = pickle.load(open(f"{MW}/{PANEL.get(z.t, z.t)}.{AL[z.prog]}/{z.r}.pkl", "rb")); ks = sorted({k for n in z.names for k in V[n]} if full else wt, key=str); w = dict(zip(ks, map(int, R64(len(ks)))))
    return np.array([sum(v * w[k] for k, v in V[n].items() if k in w) % 2 ** 64 for n in z.names], np.uint64)
def job(a):
    t, p, r = a; z = CaseG(t, p, r); h = hashes(z); H = len(h); PS = h[:, None] + h[None, :]; HR = []; GR = []; w = z.w; med = float(np.median(good(PANEL.get(t, t))[r][1])); ln = good(PANEL.get(t, t))[r][1]; n1 = (z.M * z.M) @ w; order = np.argsort(np.argsort(n1, kind="stable"), kind="stable"); up = np.triu(np.ones((H, H), bool)); fa = good(PANEL.get(t, t))[r][0]
    var = (z.M != z.M[0]).any(0); info = (H, len({z.ids[i] for i in z.c2f if i >= 0}), len(set(h.tolist())), int(var.sum()), int((var & z.keep).sum())); EX = {q: z.expected(v) if v["x"] is not None and None not in v["rf"] else None for q, v in z.P.items()}
    G1 = {tn: np.array([z.g1(i, tn) for i in range(H)]) for v in z.P.values() for tn in v["tr"]}
    def tie(v):   # pairs with the same scored features as the called pair, how many of them are right, is the call the first of them by name
        i, j = v["cl"]; m = (PS == PS[i, j]) & up; a, b = (G1[x] for x in v["tr"]); n = np.maximum(a[:, None].astype(int) + b[None, :], b[:, None].astype(int) + a[None, :]); T = np.argwhere(m); ok = n[m] >= v["target"]; f = min((tuple(x) for x in T), key=z.key); return len(T), int(ok.sum()), sorted(f) == sorted((i, j))
    for k, L in magnets(t, p, r).items():
        S = np.zeros(len(z.nd), bool); cls = collections.Counter(); pp = {x[0] for x in L}; seen = {}; mi = next((i for i in range(H) if z.c2f[i] >= 0 and z.ids[z.c2f[i]] == k), None); nT = nR = 0
        for q, i, tr in L:
            v = z.P[q]; W = lambda *x: (HR.append((t, p, r, k, q, *x)), seen.setdefault(q, x), cls.update([x[0]]))
            if q in seen: W(*seen[q]); continue
            if None in v["cl"] or None in v["rf"]: W("not in the graph"); continue
            n, ok, first = tie(v)
            if ok: W("tie", n, ok, int(first)); continue
            if v["x"] is None: W("no reads per node"); continue
            x = v["x"]; ex, T2, d = EX[q]; P = z.M[v["cl"][0]] + z.M[v["cl"][1]]; df = (P != T2) & (w > 0); C = z.score(x)
            if C is None or not df.any(): W("differs only in edges" if C is not None else "no reads"); continue
            a_, b_ = tuple(v["cl"]), tuple(v["rf"]); win = lambda X: (lambda c2: c2 is not None and bool(c2[b_] >= c2[a_] - 1e-12))(z.score(X)); short, extra = x < .5 * ex, x > 1.5 * ex + .5 * d; to, co = df & (T2 > P), df & (P > T2); f = lambda m: np.where(m, ex, x)
            qq = float((w * T2 * T2).sum()); xq = float((w * x * T2).sum()); D1 = w * (x * (P - T2) / xq - (P * P - T2 * T2) / (2 * qq)) if xq else np.zeros(len(w)); S |= (D1 > 1e-12) & ((to & short) | (co & extra))
            w0 = win(x); a1, a2 = win(f(to & short)), win(f(co & extra)); b1, b2 = win(f(short)), win(f(extra)); a3 = win(f((to & short) | (co & extra))); b3 = win(f(short | extra)); pile = co & (x > 5 * np.maximum(ex, P * d) + 5); a4 = pile.any() and win(f(pile))
            o = "true pair wins here" if w0 else "pile-up on the magnet" if a4 else "reads missing" if a1 and not a2 else "extra reads" if a2 and not a1 else "either" if a1 else "both" if a3 else "reads missing on shared nodes too" if b1 else "extra reads on shared nodes too" if b2 else "both, shared nodes too" if b3 else "unknown"; sig = w * x * x
            fl = "".join(str(int(win(f(m)))) for m in (to, co, to | co, ~(to | co)))   # true pair first when all true-only, all called-only, both, all shared nodes get the expected reads
            B = lambda m, X: round(float((X * z.ln)[m].sum())); W(o, n, ok, int(first), f"{C[a_]:.5f}", f"{C[b_]:.5f}", f"{d:.1f}", int(to.sum()), B(to, x), B(to, ex), int(co.sum()), B(co, x), B(co, P * d), f"{(sig[co].max() / sig.sum()) if co.any() else 0:.3f}", int(pile.sum()), fl)
        ra = []
        for Q2 in (pp, {q for q, v in z.P.items() if v["bad"]} - pp, {q for q, v in z.P.items() if not v["bad"]}):
            A = B2 = 0.; n = 0
            for q in Q2:
                if EX.get(q) is None: continue
                ex, T2, d = EX[q]; m = S & (T2 > 0)
                if m.any(): A += (z.P[q]["x"] * z.ln)[m].sum(); B2 += (ex * z.ln)[m].sum(); n += 1
            ra += [round(A), round(B2), n]
        res = []; g = np.random.default_rng(1); pool = np.flatnonzero(~S & (w > 0)); ct = np.zeros(len(S), bool); ct[g.choice(pool, min(len(pool), int(S.sum())), replace=False)] = True
        for sel in (S, ct):
            W1 = z.setw(w * ~sel); u = [0] * 6
            for q, v in z.P.items():
                if EX.get(q) is None or not S.any(): continue
                b = v["bad"]; on = q in seen and seen[q][0] != "tie"; e1 = bool(z.right(np.where(sel, EX[q][0], v["x"]), v)[0]); e2 = bool(z.right(v["x"], v, W1)[0]); u = [x + y for x, y in zip(u, (b and on, b and on and e1, b and on and e2, not b, (not b) and not e1, (not b) and not e2))]
            res += u
        nm_ = fa[z.c2f[mi]] if mi is not None else k; grp = [i for i in range(H) if mi is not None and h[i] == h[mi]]
        GR.append((t, p, r, k, len(pp), len(L), *info, len(grp), len({z.ids[z.c2f[i]] for i in grp}), int(bool(grp) and min(z.names[i] for i in grp) == z.names[mi] or bool(grp) and min(z.names[i] for i in grp).split(":")[0] == z.names[mi].split(":")[0]), "" if mi is None else int(order[mi]) + 1, "" if mi is None else round(ln[z.c2f[mi]] / med, 3), int(S.sum()), *ra, *res, ";".join(f"{a}={b}" for a, b in cls.most_common())))
    return HR, GR
if __name__ == "__main__":
    t0 = time.time(); out, progs, only = sys.argv[2], sys.argv[3].split(","), set(sys.argv[4:]); A = [k for k in ALLW if k[1] in progs and k[0] in os.environ.get("TESTS", " ".join(SIX)).split() and (not only or k[2] in only) and magnets(*k)]; A.sort(key=lambda k: int(k[2].split("_")[1]) - int(k[2].split("_")[2])); print("test, program, region with a magnet", len(A), flush=True); hf, gf = open(out + ".hap.tsv", "w"), open(out + ".mag.tsv", "w"); C = collections.defaultdict(collections.Counter)
    print("test", "program", "region", "magnet", "person", "class", "tied_pairs", "right_among_them", "call_is_first_name", "cos_called", "cos_true", "depth", "true_only", "bases", "expected", "called_only", "bases", "expected", "largest_share_of_signal_called_only", "pile_ups", "first_if_trueonly_calledonly_both_shared_expected", sep="\t", file=hf)
    print("test", "program", "region", "magnet", "people", "haplotypes", "paths", "distinct_sequences", "groups_after_the_mask", "variable_nodes", "variable_nodes_scored", "paths_with_the_same_scored_nodes", "distinct_sequences_with_the_same_scored_nodes", "magnet_is_first_name", "rank_of_weight", "length_over_median", "decisive", *[f"{a}_{b}" for a in ("wrong_on_it", "wrong_elsewhere", "right") for b in ("bases", "expected", "people")], *[f"{a}_{b}" for a in ("decisive", "control") for b in ("wrong", "expected_right", "leftout_right", "right_calls", "expected_wrong", "leftout_wrong")], "classes", sep="\t", file=gf)
    with ProcessPoolExecutor(int(sys.argv[1])) as x:
        for H, G in x.map(job, A):
            for y in H: print(*y, sep="\t", file=hf, flush=True); C[y[0], y[1]][y[5]] += 1
            for y in G: print(*y, sep="\t", file=gf, flush=True)
    for k in sorted(C, key=lambda k: (SIX.index(k[0]), k[1])): print(*k, sum(C[k].values()), dict(C[k].most_common()))
    print("done", round(time.time() - t0), "s")
