# one region of one test with a graph program (FastGA, wfmash, COSIGT), nodes only: people, calls, right or wrong of any pair of panel sequences, tied pairs, expected reads
# FastGA and wfmash: sqrt(ln(H/n)) weights, COSIGT: no weights. All three: the COSIGT mask, pairs within 1e-10 of the best are tied and the first in the order of the names wins (cosigt_tie_order of impg)
import collections, functools, glob, gzip, math, os, pickle, sys, numpy as np
from s2 import good, allrows, base, ov, split
from load import *
_a = sys.argv; sys.argv = ["x", "none"]; _g = {}; exec(open(D0 + "maskall.py").read().split("if __name__=='__main__':")[0], _g); sys.argv = _a
MG, PG, MW = _g["G"], _g["P"], _g["W"]; NEW = _g["M"] + "/genotype-human-new"; AL = {"FastGA": "impgd", "wfmash": "impgw"}; COSD = D0 + "why-magnets/cos"
def nodes(p, prog, r):   # the COSIGT graphs of sv-hgsvc are on tux06, copied to svgraphs. path names in graph order, node names, copies (paths x nodes), kept by the mask, node lengths
    if prog == "COSIGT":
        d = (D0 + "why-magnets/svgraphs" if p == "sv-hgsvc" else MG[p]) + f"/cosigt/{r}"; L = [l.rstrip("\n").split("\t") for l in gzip.open(f"{d}/paths/{r}.tsv.gz", "rt")]; keep = np.array([l.strip() == "1" for l in open(f"{d}/paths/{r}.mask.tsv")]); ln = np.array([int(l.split("\t")[1]) for l in open(f"{d}/view/{r}.node.length.tsv")])
        M = np.array([x[1:] for x in L[1:]], np.float64); assert M.shape[1] == len(keep) == len(ln); return [x[0] for x in L[1:]], L[0][1:], M, keep, ln
    V, keep, wt = pickle.load(open(f"{MW}/{p}.{AL[prog]}/{r}.pkl", "rb")); names = [k for k in V if ":" in k]; nd = sorted({k for n in names for k in V[n] if isinstance(k, str)}, key=lambda k: (len(k), k)); ix = {k: i for i, k in enumerate(nd)}; M = np.zeros((len(names), len(nd)))
    for i, n in enumerate(names):
        for k, v in V[n].items():
            if isinstance(k, str): M[i, ix[k]] = v
    ln = {l.split("\t")[1]: len(l.split("\t")[2].strip()) for l in open(f"{MG[p]}/{AL[prog]}/{r}/g.gfa") if l[0] == "S"}
    return names, nd, M, np.array([k in keep for k in nd]), np.array([ln[k] for k in nd])
def reads(t, prog, r, s, nd, ln):   # reads per base of every node
    p = PANEL.get(t, t)
    if prog == "COSIGT":
        f = f"{COSD}/{t}/{r}/{s}.gafpack.gz"
        if not os.path.exists(f): return None
        a, b = [l.rstrip("\n").split("\t") for l in gzip.open(f, "rt")][:2]; h = dict(zip(a[1:], b[1:])); return np.array([float(h[k]) for k in nd])
    al = AL[prog]; f = glob.glob((f"{NEW}/{t}/out/all/run/{al}" if t.endswith("new") else PG[p, al]) + f"/{r}/{s}.pack.tsv*")
    if not f: return None
    cov = {l.split("\t")[0]: float(l.split("\t")[2]) for l in (gzip.open(f[0], "rt") if f[0].endswith(".gz") else open(f[0])) if l[0] != "#"}; return np.array([cov.get(k, 0.) / n for k, n in zip(nd, ln)])
class CaseG:
    def __init__(s, t, prog, r, people=None):
        s.t, s.prog, s.r = t, prog, r; rows, best = allrows(); s.new = t.endswith("new"); p = PANEL.get(t, t); s.names, s.nd, s.M, s.keep, s.ln = nodes(p, prog, r); names, ln, ids, s.o = good(p)[r]; fx = {n: i for i, n in enumerate(names)}; s.c2f = [fx.get(n, -1) for n in s.names]; s.ids = ids
        H = len(s.names); car = (s.M > 0).sum(0); s.car = car; s.w1 = np.where(car > 0, np.log(H / np.maximum(car, 1)), 0.) if prog != "COSIGT" else np.ones(len(s.nd)); s.w = s.w1 * s.keep; s.W0 = s.setw(s.w); ix = {n: i for i, n in enumerate(s.names)}; s.P = {}
        by = [split(n) for n in s.names]
        for (q, x), y in rows[t][prog].items():
            if x != r or y[7] != "ok" or (people and q not in people): continue
            tr = (base(y[3]), base(y[4]))
            if any(z not in s.o for z in tr): continue
            f = lambda n: ix[base(n)] if base(n) in ix else ov(by, n)
            s.P[q] = dict(tr=tr, y=y, cl=[f(n) for n in y[1:3]], rf=[f(n) for n in (tuple(b[1] for b in best[t][q, r]) if s.new else tr)], target=sum(bool(s.o[z][0].any()) for z in tr) if s.new else 2)
        for q, v in s.P.items(): v["x"] = None if os.environ.get("NOREADS") else reads(t, prog, r, q, s.nd, s.ln); v["bad"] = s.nright(v["cl"], v) < v["target"]
    def setw(s, w): g = (s.M * w) @ s.M.T; d = np.diag(g); return w, d[:, None] + d[None, :] + 2 * g
    def g1(s, i, tn): return s.c2f[i] >= 0 and bool(s.o[tn][0][s.c2f[i]])
    def nright(s, p, v): i, j = p; a, b = v["tr"]; return max(s.g1(i, a) + s.g1(j, b), s.g1(i, b) + s.g1(j, a))
    def key(s, p): return "$".join(s.names[i] for i in sorted(p))
    def score(s, x, W=None):
        w, n2 = W or s.W0; sn = float((w * x * x).sum())
        if sn == 0: return None
        d = s.M @ (w * x); return (d[:, None] + d[None, :]) / np.sqrt(np.maximum(n2, 1e-300) * sn)
    def call(s, x, W=None, eps=1e-10):   # called pair and the tied pairs
        c = s.score(x, W)
        if c is None: return None, []
        T = [tuple(p) for p in np.argwhere(np.triu(c > c.max() - eps))]; return min(T, key=s.key), T
    def right(s, x, v, W=None): p, T = s.call(x, W); return (None if p is None else s.nright(p, v) >= v["target"]), p
    def expected(s, v): # reads per base and copy of the true pair: median over all its unmasked nodes weighted by their length, also those that every path has
        T = s.M[v["rf"][0]] + s.M[v["rf"][1]]; m = (T > 0) & s.keep
        if not m.any(): m = T > 0
        z = v["x"][m] / T[m]; o = np.argsort(z); c = np.cumsum((s.ln[m] * T[m])[o]); d = float(z[o][np.searchsorted(c, c[-1] / 2)]); return T * d, T, d
