# SYNG, every magnet of every test (panel sequence called wrongly in 3 or more people of a region, perm.py): what gives the wrong pair a higher score than the true pair, person by person, and what the same syncmers do in the other people of the region
# magsyng.py JOBS [REGION...] -> magsyng.hap.tsv (one row per wrong haplotype on a magnet), magsyng.mag.tsv (one row per magnet)
import os, sys, collections, pickle, time, statistics as st, numpy as np, io, tarfile, glob
from concurrent.futures import ProcessPoolExecutor
import slib; from s2 import *
WR = {k: v for k, v in pickle.load(open(D0 + "why-magnets/wrong.pkl", "rb")).items() if k[1] == "SYNG"}
def magnets(t, r):   # class of equal sequences or name -> [(person, call, true name)]
    ids = good(PANEL.get(t, t))[r][2]; g = collections.defaultdict(list)
    for s, i, tr in WR[t, "SYNG", r]: g[ids[i] if isinstance(i, int) else i].append((s, i, tr))
    if os.environ.get("ALLWRONG"): return {"all": [x for v in g.values() for x in v]} if g else {}   # every wrong haplotype of the region as one group
    return {k: v for k, v in g.items() if len({x[0] for x in v}) >= 3}
def job(a):
    t, c, regs = a; W = walks(t, c, set(regs)); rows, best = allrows(); Q = sorted({q for q, r in rows[t]["SYNG"] if r in set(regs)}); D = {q: counts(t, c, q, set(regs)) for q in Q}; H = []; G = []
    for r in regs:
        z = Case(t, r, W[r], {q: D[q][r] for q in Q if r in D[q]}); R = z.R; w = R.w; n1 = (R.M * R.M) @ w; order = np.argsort(np.argsort(n1, kind="stable"), kind="stable"); EX = {}
        for q, v in z.P.items(): EX[q] = z.expected(v) if None not in v["rf"] else None
        for k, L in magnets(t, r).items():
            S = np.zeros(len(R.keys), bool); push = np.zeros(len(R.keys)); mi = None; cls = collections.Counter(); pp = {x[0] for x in L}; seen = {}
            for q, i, tr in L:
                v = z.P.get(q); y = rows[t]["SYNG"][q, r]
                if v is None: H.append((t, r, k, q, "person not rebuilt")); cls["person not rebuilt"] += 1; continue
                if None in v["rf"]: H.append((t, r, k, q, "true sequence not among the candidates")); cls["true sequence not among the candidates"] += 1; continue
                if None in v["cl"]: H.append((t, r, k, q, "call not found")); cls["call not found"] += 1; continue
                nm_ = z.fa[i] if isinstance(i, int) else i; j = [m for m, n in zip(v["cl"], y[1:3]) if base(n) == nm_]; mi = j[0] if j else mi
                if q in seen: H.append(seen[q]); cls[seen[q][4]] += 1; continue
                x = v["x"]; ex, T2, dn, de = EX[q]; P = R.M[v["cl"][0]] + R.M[v["cl"][1]]; ws = w > 0; df = (P != T2) & ws
                if not df.any(): o = "no scored difference"; row = (t, r, k, q, o); H.append(row); seen[q] = row; cls[o] += 1; continue
                sc = R.score(x, z.W0)
                if sc is None: row = (t, r, k, q, "no reads"); H.append(row); seen[q] = row; cls[row[4]] += 1; continue
                C = sc[0]; a_, b_ = tuple(v["cl"]), tuple(v["rf"]); win = lambda X: (lambda c2: c2 is not None and bool(c2[0][b_] >= c2[0][a_] - 1e-12))(R.score(X, z.W0))   # no reads left: no winner
                lo = max(dn, 1); short = (x < .5 * ex); extra = x > 1.5 * ex + .5 * lo; to, co = df & (T2 > P), df & (P > T2); f = lambda m: np.where(m, ex, x)
                qq = float((w * T2 * T2).sum()); xq = float((w * x * T2).sum()); D1 = w * (x * (P - T2) / xq - (P * P - T2 * T2) / (2 * qq)) if xq else np.zeros(len(w)); dec = (D1 > 1e-12) & ((to & short) | (co & extra)); S |= dec; push += np.maximum(D1, 0) * df
                w0 = win(x); a1, a2 = win(f(to & short)), win(f(co & extra)); b1, b2 = win(f(short)), win(f(extra)); a3 = win(f((to & short) | (co & extra))); b3 = win(f(short | extra)); pile = co & (x > 5 * np.maximum(ex, P * np.where(R.isn, dn, de)) + 5) & R.isn; a4 = pile.any() and win(f(pile))
                o = "true pair wins here" if w0 else "pile-up on the magnet" if a4 else "reads missing" if a1 and not a2 else "extra reads" if a2 and not a1 else "either" if a1 else "both" if a3 else "reads missing on shared syncmers too" if b1 else "extra reads on shared syncmers too" if b2 else "both, shared syncmers too" if b3 else "unknown"
                fl = "".join(str(int(win(f(m)))) for m in (to, co, to | co, ~(to | co))); rt = lambda X: bool(z.right(X, v)[0]); sig = w * x * x; top = sig[co].max() / sig.sum() if co.any() and sig.sum() else 0; n_ = to & R.isn; m_ = co & R.isn
                row = (t, r, k, q, o, f"{C[a_]:.5f}", f"{C[b_]:.5f}", f"{dn:.1f}", int(n_.sum()), int(x[n_].sum()), round(float(ex[n_].sum()), 1), int(m_.sum()), int(x[m_].sum()), round(float((P * dn)[m_].sum()), 1), f"{top:.3f}", int(pile.sum()), int(rt(f(to & short))), int(rt(f((to & short) | (co & extra)))), int(rt(ex)), v["target"], int(z.nright(v["cl"], v)), fl); H.append(row); seen[q] = row; cls[o] += 1
            # the same decisive syncmers in the people of the region who carry them (short ones) or lack them (extra ones)
            ra = {}
            for nm2, Q2 in (("wrong on it", pp), ("wrong elsewhere", {q for q, v in z.P.items() if v["bad"]} - pp), ("right", {q for q, v in z.P.items() if not v["bad"]})):
                a = b = c1 = d1 = n = m = 0.
                for q in Q2:
                    if EX.get(q) is None: continue
                    ex, T2, dn, de = EX[q]; x = z.P[q]["x"]; h = S & R.isn & (T2 > 0); g = S & R.isn & (T2 == 0)
                    if h.any(): a += x[h].sum(); b += ex[h].sum(); n += 1
                ra[nm2] = (a, b, n)
            # counterfactual in all people of the region: the decisive syncmers and pairs get their expected reads, or are left out; control: as many other scored features of the region
            g = np.random.default_rng(1); pool = np.flatnonzero(~S & (w > 0)); ct = np.zeros(len(S), bool); ct[g.choice(pool, min(len(pool), int(S.sum())), replace=False)] = True; res = {}
            for nm2, sel in (("S", S), ("C", ct)):
                W1 = R.setw(w * ~sel); u = [0] * 6
                for q, v in z.P.items():
                    if EX.get(q) is None: continue
                    b = v["bad"]; e1 = bool(z.right(np.where(sel, EX[q][0], v["x"]), v)[0]); e2 = bool(z.right(v["x"], v, W1)[0]); on = q in pp
                    u[0] += b and on; u[1] += b and on and e1; u[2] += b and on and e2; u[3] += not b; u[4] += (not b) and not e1; u[5] += (not b) and not e2
                res[nm2] = u
            G.append((t, r, k, len(pp), len(L), R.H, len(R.keys), int(S.sum()), "" if mi is None else int(order[mi]) + 1, "" if mi is None else round(float(n1[mi] / np.median(n1)), 3), *[f"{x:.1f}" for nm2 in ("wrong on it", "wrong elsewhere", "right") for x in ra[nm2]], *res["S"], *res["C"], ";".join(f"{a}={b}" for a, b in cls.most_common())))
    return H, G
OUT = os.environ.get("OUT", "magsyng")
if __name__ == "__main__":
    t0 = time.time(); only = set(sys.argv[2:]); J = collections.defaultdict(list)
    for t, p, r in WR:
        if (not only or r in only) and magnets(t, r): J[t, r.split("_")[0]].append(r)
    A = [(t, c, v[i:i + 4]) for (t, c), v in J.items() for i in range(0, len(v), 4)]; print("regions with a magnet", sum(len(v) for v in J.values()), "jobs", len(A), flush=True); hf, gf = open(OUT + ".hap.tsv", "w"), open(OUT + ".mag.tsv", "w")
    print("test", "region", "magnet", "person", "class", "cos_called", "cos_true", "depth", "true_only", "reads", "expected", "called_only", "reads", "expected", "largest_share_of_signal_called_only", "pile_ups", "right_if_missing_raised", "right_if_missing_raised_and_extra_cut", "right_if_all_expected", "target", "right_now", "first_if_trueonly_calledonly_both_shared_expected", sep="\t", file=hf)
    print("test", "region", "magnet", "people", "haplotypes", "candidates", "features", "decisive", "rank_of_weight", "weight_over_median", *[f"{a}_{b}" for a in ("wrong_on_it", "wrong_elsewhere", "right") for b in ("reads", "expected", "people")], *[f"{a}_{b}" for a in ("decisive", "control") for b in ("wrong", "expected_right", "leftout_right", "right_calls", "expected_wrong", "leftout_wrong")], "classes", sep="\t", file=gf); C = collections.defaultdict(collections.Counter)
    with ProcessPoolExecutor(int(sys.argv[1])) as x:
        for H, G in x.map(job, A):
            for y in H: print(*y, sep="\t", file=hf, flush=True); C[y[0]][y[4]] += 1
            for y in G: print(*y, sep="\t", file=gf, flush=True)
    for t in SIX: print(t, sum(C[t].values()), dict(C[t].most_common()))
    print("done", round(time.time() - t0), "s")
