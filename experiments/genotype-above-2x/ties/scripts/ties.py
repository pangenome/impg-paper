"""Fast evaluation of the calls of a new rule: all pairs of candidates of a region, all people, the four depths, with matrix products.
  R = Region(INPUT, REGION)     INPUT = impgd (FastGA), impgw (wfmash) or syng
  R.i, R.j                      the two candidates of every pair, R.prior(t) = place of each pair in the order that impg uses for equal scores (people x pairs, small = first)
  R.cos(t, keep, w)             cosine of every pair for the people of test t, features keep with weights w (people x pairs)
  R.pick(score, prior, eps)     the call of every person: highest score, equal within eps goes to the first of prior
  R.high(call)                  right haplotypes (QV over 33) of a call, 0, 1 or 2 per person, -1 = not in the tables of the paper"""
import os, sys, math, numpy as np
sys.path.insert(0, '/moosefs/guarracino/impg-paper/genotype-above-2x/scripts'); import harness as h
G = h.G; O = f'{G}/ideas/ties'; TESTS = ('cmrg-1X', 'cmrg-2X', 'cmrg-5X', 'cmrg-hprc'); DEPTH = dict(zip(TESTS, ('1X', '2X', '5X', '30X'))); PROG = {'impgd': 'fastga', 'impgw': 'wfmash', 'syng': 'syng'}; EPS = 1e-10
class Region:
    def __init__(s, inp, r, tests=TESTS, out=False, truth=True):   # out: every person without the own two sequences among the candidates (a person that is not in the panel), truth False: nothing about the true haplotypes, for call.py
        s.inp, s.r, s.tests, s.out = inp, r, tests, out; Z = {t: np.load(f'{G}/feat/{inp}/{t}/{r}.npz') for t in tests}; z = Z[tests[0]]; s.names = [str(n) for n in z['names']]; s.M = z['M'].astype('f8'); s.isnode = z['isnode']; s.kept = z['kept']; s.length = z['length'].astype('f8'); s.H = len(s.names); s.keys = z['keys']
        for t in tests[1:]: assert (Z[t]['M'] == z['M']).all() and (Z[t]['kept'] == s.kept).all() and (Z[t]['names'] == z['names']).all()
        T = h.truth(tests[0]) if truth else {}; s.people = [str(p) for p in z['samples']]; s.ok = np.array([(p, r) in T for p in s.people]); assert all([str(p) for p in Z[t]['samples']] == s.people for t in tests)
        s.X = {t: Z[t]['X'].astype('f8') for t in tests}; s.car = (s.M > 0).sum(0); s.w = np.log(s.H / np.maximum(s.car, 1)); s.i, s.j = np.triu_indices(s.H)
        if inp == 'syng':
            p = np.array([n.rsplit(':', 1)[0] for n in s.names]); u = (s.i == s.j) | (p[s.i] != p[s.j]); s.i, s.j = s.i[u], s.j[u]; s.anchors = z['anchors']; s.start = np.array([int(n.rsplit(':', 1)[1].split('-')[0]) for n in s.names]); s.path = p
        else:
            o = z['graph_order']; k = ['$'.join(s.names[q] for q in sorted((a, b), key=lambda q: o[q])) for a, b in zip(s.i, s.j)]; s.rank = np.empty(len(k), 'i8'); s.rank[np.argsort(np.array(k, dtype=object), kind='stable')] = np.arange(len(k))
            if truth: y = np.load(f"{O}/data/reason/cmrg-hprc.{inp}/{r}.npz"); s.low, s.copy = y['low'], y['copy']
        s.gram, s.own = {}, {}
        if not truth: return
        m = h.mat(h.SET[tests[0]], r); s.row = np.array([-1 if (x := m.ix(n)) is None else x for n in s.names]); s.q = m.q; s.tr = np.array([[m.t[x] for x in T[p, r]] if (p, r) in T else [0, 0] for p in s.people]); s.gram = {}
        qa, qb = s.q[s.row][:, s.tr[:, 0]].T, s.q[s.row][:, s.tr[:, 1]].T; qa[:, s.row < 0] = qb[:, s.row < 0] = 0; a, b, c, d = qa[:, s.i], qb[:, s.j], qb[:, s.i], qa[:, s.j]   # people x pairs
        s.mine = np.array([[n.split('#')[0] == p for n in s.names] for p in s.people]); s.allow = ~(s.mine[:, s.i] | s.mine[:, s.j]) if out else None
        s.hiA = np.where(a + b >= c + d, (a > 33).astype('i1') + (b > 33), (c > 33).astype('i1') + (d > 33)); s.hiB = np.where(d + c >= b + a, (d > 33).astype('i1') + (c > 33), (b > 33).astype('i1') + (a > 33)); s.qsum = np.maximum(a + b, c + d); s.own = {}   # first name first, second name first
    def unit(s, t, keep, w=None):   # one candidate alone: dot, norm
        w = s.w if w is None else w; A = s.M[:, keep] * w[keep]; return s.X[t][:, keep] @ A.T, A
    def cos(s, t, keep, w=None, key=None):   # key: name of (keep, w), the products of the candidates are kept under this name
        if s.out: return s.cosout(t, keep, w, key)
        w = s.w if w is None else w; k = np.flatnonzero(keep & (w > 0) & (s.car > 0)); X = s.X[t][:, k]; no = ~(X @ w[k] > 0)
        if key not in s.gram or key is None: A = s.M[:, k]; g = (A * w[k]) @ A.T; q = np.diag(g); s.gram[key] = np.sqrt(np.maximum(q[s.i] + q[s.j] + 2 * g[s.i, s.j], 0)), np.sqrt(q)
        n, n1 = s.gram[key]; d = (X * w[k]) @ s.M[:, k].T; nx = np.sqrt((X * X) @ w[k]); nx[nx == 0] = 1
        c = np.divide(d[:, s.i] + d[:, s.j], n * nx[:, None], out=np.zeros((len(X), len(s.i))), where=n > 0); own = np.divide(d, n1 * nx[:, None], out=np.zeros_like(d), where=n1 > 0)
        if no.any():   # no read on a feature with weight: impg takes weight 1
            k = np.flatnonzero(keep & (s.car > 0)); A = s.M[:, k]; g = A @ A.T; q = np.diag(g); n = np.sqrt(np.maximum(q[s.i] + q[s.j] + 2 * g[s.i, s.j], 0)); y = s.X[t][no][:, k]; e = y @ A.T; ny = np.sqrt((y * y).sum(1)); ny[ny == 0] = 1
            c[no] = np.divide(e[:, s.i] + e[:, s.j], n * ny[:, None], out=np.zeros((no.sum(), len(s.i))), where=n > 0); own[no] = np.divide(e, np.sqrt(q) * ny[:, None], out=np.zeros_like(e), where=q > 0)
        return c, own, d
    def cosout(s, t, keep, w, key):   # the same without the own sequences: rarity weights of the smaller panel, w = factor on them
        f = np.ones(len(s.w)) if w is None else np.divide(w, s.w, out=np.zeros(len(w)), where=s.w > 0); P = len(s.people); c = np.full((P, len(s.i)), -np.inf); own = np.zeros((P, s.H)); D = np.zeros((P, s.H))
        for p in range(P):
            q = ~s.mine[p]; car = (s.M[q] > 0).sum(0); k = np.flatnonzero(keep & (car > 0)); v = np.log(q.sum() / car[k]) * f[k]; x = s.X[t][p, k]; v = v if (x * v).any() else np.ones(len(k)); A = s.M[:, k]; z = (key, p, bool((v == 1).all())); 
            if key is None or z not in s.gram: g = (A * v) @ A.T; e = np.diag(g); s.gram[z] = np.sqrt(np.maximum(e[s.i] + e[s.j] + 2 * g[s.i, s.j], 0)), np.sqrt(e)
            n, n1 = s.gram[z]; d = A @ (x * v); nx = math.sqrt((x * x) @ v) or 1.; u = np.divide(d[s.i] + d[s.j], n * nx, out=np.zeros(len(s.i)), where=n > 0); c[p, s.allow[p]] = u[s.allow[p]]; own[p] = np.divide(d, n1 * nx, out=np.zeros(s.H), where=n1 > 0); D[p] = d
        return c, own, D
    def base(s, t):   # score of impg today, cosine of every candidate alone
        if t not in s.own: c, own, d = s.cos(t, s.kept, key='kept'); s.own[t] = c, own, d
        return s.own[t]
    def prior(s, t):
        if s.inp != 'syng': return s.rank[None]
        if ('p', t) not in s.own:
            c, own, d = s.base(t); P = np.empty((len(own), len(s.i)), 'i8')
            for p in range(len(own)):   # larger dot product, then the order of the candidates alone
                o = np.array(sorted(range(s.H), key=lambda k: (-round(own[p, k], 12), -s.anchors[k], s.path[k], s.start[k]))); at = np.empty(s.H, 'i8'); at[o] = np.arange(s.H); a, b = np.minimum(at[s.i], at[s.j]), np.maximum(at[s.i], at[s.j]); e = np.round(d[p, s.i] + d[p, s.j], 7); P[p, np.lexsort((b, a, -e))] = np.arange(len(a))
            s.own['p', t] = P
        return s.own['p', t]
    def pick(s, S, prior, eps=EPS):
        if s.out: S = np.where(s.allow, S, -np.inf)
        return np.where(S >= S.max(1, keepdims=True) - eps, prior, np.iinfo('i8').max).argmin(1)
    def high(s, t, c):
        own = s.base(t)[1]; p = np.arange(len(c)); a, b = s.i[c], s.j[c]; f = np.round(own[p, a], 12) >= np.round(own[p, b], 12); return np.where(s.ok, np.where(f, s.hiA[p, c], s.hiB[p, c]), -1)
def part(which): P = h.part('cmrg-hprc'); return sorted([r for r, v in P.items() if v == which], key=lambda r: int(r.split('_')[1]) - int(r.split('_')[2]))
