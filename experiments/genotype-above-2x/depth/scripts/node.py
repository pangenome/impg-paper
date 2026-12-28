#!/usr/bin/env python3
"""Likelihood of the depth node by node: every node of the region is one observation for every pair (also the nodes that the pair lacks), expected coverage = depth of one haplotype x copies in the pair.
Alone, and added to the cosine of impg with one weight. Usage: node.py INPUT PROCESSES SET   (SET = alone or cos)"""
import sys, itertools, numpy as np, numba as nb, ev, pp
from scipy.special import gammaln
CM = 8
@nb.njit(cache=True, fastmath=True)
def pairsum(M, I, J, tab):   # tab: nodes x copies x people, sum over the nodes for every pair
    P = len(I); S = tab.shape[2]; C = tab.shape[1] - 1; o = np.zeros((P, S))
    for p in range(P):
        a, b = M[I[p]], M[J[p]]
        for n in range(M.shape[1]):
            c = min(a[n] + b[n], C); t = tab[n, c]
            for s in range(S): o[p, s] += t[s]
    return o
def classes(M, tab):   # nodes with the same copies in all candidates are added up first
    _, first, inv = np.unique(np.minimum(M, CM).astype('u1'), axis=1, return_index=True, return_inverse=True); inv = inv.ravel(); t = np.zeros((len(first),) + tab.shape[1:]); np.add.at(t, inv, tab); return np.minimum(M, CM)[:, first].astype('i8'), t
def logp(k, mu, phi):   # Poisson or negative binomial without the constant of k
    if phi == 0: return k * np.log(mu) - mu
    r = 1 / phi; return k * np.log(mu / (mu + r)) - r * np.log1p(mu / r)
def full(k, mu, phi):
    if phi == 0: return k * np.log(mu) - mu - gammaln(k + 1)
    r = 1 / phi; return gammaln(k + r) - gammaln(r) - gammaln(k + 1) + k * np.log(mu / (mu + r)) - r * np.log1p(mu / r)
def table(X, L, lam, unit, phi, bg, out, w):   # nodes x copies x people
    c = np.arange(CM + 1.) + 0.; c[0] = bg; u = unit[:, None, None]; k = (X.T[:, None, :]) * u; mu = lam[None, None, :] * c[None, :, None] * u
    if out == 0: t = logp(k, mu, phi)
    else: f = full(k, mu, phi); g = np.logaddexp.reduce(np.stack([full(k, lam[None, None, :] * v * u, phi) for v in (.03, .5, 1, 2, 3, 4, 6, 8)]), axis=0) - np.log(8); t = np.logaddexp(np.log(1 - out) + f, np.log(out) + g)
    return t * w[:, None, None]
def spacing(R):   # bases that one feature stands for
    if R.inp != 'syng': return R.length[R.isnode].astype(float)
    n = R.isnode; return np.full(n.sum(), np.median(R.len) / max(np.median((R.M[:, n] > 0).sum(1)), 1))
def rules(R, mode):
    C, T, O = ev.base(R); tie = ev.order(R, O, T); o = {'impg': ev.pick(C, 1e-10, tie)}; n = R.isnode; M = R.M[:, n].astype('i8'); X = R.X[:, n]; k = R.kept[n]; L = spacing(R); lam, _ = pp.depth(R); lam = np.maximum(lam, 1e-3); rd = 88. if R.inp == 'syng' else 150.
    V = {'length/read, Poisson': (L / rd, 0, 0, np.ones(len(L))), 'length/read, NB .05': (L / rd, .05, 0, np.ones(len(L))), 'length/read, Poisson, outlier .01': (L / rd, 0, .01, np.ones(len(L))), 'length/read, NB .05, outlier .01': (L / rd, .05, .01, np.ones(len(L))),
         'node = 1, weight length/read up to 1, NB .05': (np.maximum(L / rd, 1), .05, 0, np.minimum(L / rd, 1)), 'node = 1, weight length/read up to 1, NB .05, outlier .01': (np.maximum(L / rd, 1), .05, .01, np.minimum(L / rd, 1)),
         'node = 1, weight 1, NB .05': (np.maximum(L / rd, 1), .05, 0, np.ones(len(L))), 'node = 1, weight .2, NB .05, outlier .01': (np.maximum(L / rd, 1), .05, .01, np.full(len(L), .2)), 'node = 1, weight sqrt, NB .05, outlier .01': (np.maximum(L / rd, 1), .05, .01, np.minimum(np.sqrt(L / rd), 1))}
    for (name, (u, phi, out, w)), sel in itertools.product(V.items(), ('all', 'used')):
        q = np.ones(len(k), bool) if sel == 'all' else k
        if not q.any(): q = np.ones(len(k), bool)
        m, t = classes(M[:, q], table(X[:, q], L[q], lam, u[q], phi, .03, out, w[q])); LL = pairsum(m, R.I, R.J, t).T; o[f'{name} | {sel} nodes | alone'] = ev.pick(LL, 1e-9, tie)
        for b in (1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2): o[f'{name} | {sel} nodes | cosine + {b:g} x'] = ev.pick(C + b * LL, 1e-10, tie)
    return o
if __name__ == '__main__':
    inp, n = sys.argv[1], int(sys.argv[2]); ev.log(f'start {inp}'); res = ev.run(inp, ev.CMRG, rules, n, mode=None); c, N = ev.table(res); print('rule', *(ev.LAB[t] for t in ev.CMRG), 'sum', 'repaired/spoiled/changed at 1X 2X 5X 30X', sep='\t')
    for k in c: d = ev.compare(res, 'impg', k); print(k, *(c[k][t] for t in ev.CMRG), sum(c[k].values()), *('/'.join(map(str, d[t])) for t in ev.CMRG), sep='\t')
    ev.log(f'end, haplotypes {dict(N)}')
