# one region of one test with SYNG: people, calls, true pairs, right or wrong of any pair of candidates, expected reads, counterfactual calls
import collections, pickle, functools, numpy as np
from slib import *; from load import *
base = lambda n: n.split("(")[0]
@functools.lru_cache(None)
def good(p): return pickle.load(open(D0 + f"why-magnets/good.{p}.pkl", "rb"))
@functools.lru_cache(None)
def allrows(): return load()
class Case:
    def __init__(s, t, r, W, C, people=None):   # C: person -> (reads per syncmer, reads per pair, masked)
        s.t, s.r = t, r; rows, best = allrows(); X = next(iter(C.values()))[2]; s.R = Reg(W, X); s.W0 = s.R.setw(); s.new = t.endswith("new"); names, s.ln, s.ids, s.o = good(PANEL.get(t, t))[r]; s.fa = names
        by = collections.defaultdict(list)
        for i, n in enumerate(names):
            try: c, a, b = split(n); by[c].append((a, b, i))
            except ValueError: pass
        s.c2f = []   # candidate -> panel name of the FASTA file with the largest overlap
        for c, a, b, _ in s.R.names:
            z = [(min(b, y) - max(a, x), i) for x, y, i in by.get(c, ())]; s.c2f.append(max(z)[1] if z and max(z)[0] > 0 else -1)
        s.P = {}
        for q in sorted(C):
            y = rows[t]["SYNG"].get((q, r))
            if not y or y[7] != "ok": continue
            N, E, X2 = C[q]; assert X2 == X; tr = (base(y[3]), base(y[4]))
            if any(x not in s.o for x in tr): continue
            rf = [ov(s.R.names, n) for n in (tuple(b[1] for b in best[t][q, r]) if s.new else y[3:5])]; cl = [ov(s.R.names, n) for n in y[1:3]]
            s.P[q] = dict(x=s.R.x(N, E), tr=tr, rf=rf, cl=cl, target=sum(bool(s.o[x][0].any()) for x in tr) if s.new else 2, y=y)
        for q, v in s.P.items(): v["bad"] = None not in v["cl"] and s.nright(v["cl"], v) < v["target"]
    def g1(s, i, tn): return s.c2f[i] >= 0 and bool(s.o[tn][0][s.c2f[i]])
    def nright(s, p, v): i, j = p; a, b = v["tr"]; return max(s.g1(i, a) + s.g1(j, b), s.g1(i, b) + s.g1(j, a))
    def depth(s, v):   # reads per copy: median over all the unmasked syncmers (and pairs) of the true pair, also those that every candidate has
        T = s.R.M[v["rf"][0]] + s.R.M[v["rf"][1]]; o = []
        for k in (s.R.isn, ~s.R.isn): m = k & (T > 0); o.append(float(np.median(v["x"][m] / T[m])) if m.any() else 0.)
        return T, o[0], o[1]
    def expected(s, v): T, dn, de = s.depth(v); return T * np.where(s.R.isn, dn, de), T, dn, de
    def right(s, x, v, W=None):   # right call with these reads?
        p, T = s.R.call(x, W or s.W0)
        return None if p is None else s.nright(p, v) >= v["target"], p
def cases(t, regions, ex):   # all people of a test for some regions of one chromosome
    c = regions[0].split("_")[0]; W = walks(t, c, set(regions)); rows, best = allrows(); Q = sorted({q for q, r in rows[t]["SYNG"] if r in set(regions)}); D = dict(zip(Q, ex.map(counts, [t] * len(Q), [c] * len(Q), Q, [set(regions)] * len(Q))))
    return {r: Case(t, r, W[r], {q: D[q][r] for q in Q if r in D[q]}) for r in regions}
