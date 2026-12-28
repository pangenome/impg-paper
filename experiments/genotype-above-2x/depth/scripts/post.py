#!/usr/bin/env python3
"""From a likelihood of every pair to a call: the pair with the highest likelihood, or the pair with the most haplotypes that are expected to be nearly equal to those of the person (sum over all pairs, weight = their probability).
Nearly equal = the bases of the graph that only one of two candidates has are under 1 in 2,000 (max of the two directions). Usage: post.py INPUT PROCESSES"""
import sys, itertools, numpy as np, numba as nb, ev, pp, pp3, simcal
@nb.njit(cache=True, fastmath=True)
def expected(LL, I, J, s, tau, cut):   # people x pairs: index of the best call
    S, P = LL.shape; o = np.zeros(S, np.int64)
    for q in range(S):
        m = LL[q].max(); k = np.flatnonzero(LL[q] >= m - cut * tau); p = np.exp((LL[q][k] - m) / tau); p /= p.sum(); best = -1.; bl = 0.
        for c in k:
            i, j = I[c], J[c]; e = 0.
            for t in range(len(k)): a, b = I[k[t]], J[k[t]]; e += p[t] * max(s[i, a] + s[j, b], s[i, b] + s[j, a])
            if e > best + 1e-9 or (e > best - 1e-9 and LL[q, c] > bl): best = max(e, best); bl = LL[q, c]; o[q] = c
    return o
def near(R, f=1., c=2000.):
    n = R.isnode; d = simcal.dist(R.M[:, n].astype('i8'), (R.length[n] if R.inp != 'syng' else np.ones(n.sum())).astype(float)); L = np.minimum(R.len[:, None], R.len[None]); s = (np.maximum(d, d.T) * f / L < 1 / c).astype(float); np.fill_diagonal(s, 1); return s
def rules(R):
    C, T, O = ev.base(R); tie = ev.order(R, O, T); o = {'impg': ev.pick(C, 1e-10, tie)}; U, s, z = pp.reads(R); lam, n = pp.depth(R); I, J = R.I, R.J; L2 = (R.len[I] + R.len[J]) / 150.; a1, a2, F = pp3.group(U, s, z, len(R.samples)); sim = near(R)
    for eps in (.01, .001):
        B = pp3.frag_ll(U, a1, a2, F, I, J, eps)
        for g in (0, .5, .75, 1):
            LL = B - g * lam[:, None] * L2 / 2; o[f'eps{eps} g{g} highest'] = ev.pick(LL, 1e-9, tie)
            for tau in (1, 1.5, 2, 3, 5): o[f'eps{eps} g{g} expected, tau {tau}'] = expected(LL, I, J, sim, float(tau), 15.)
    return o
if __name__ == '__main__':
    inp, n = sys.argv[1], int(sys.argv[2]); ev.log(f'start {inp}'); res = ev.run(inp, ev.CMRG, rules, n); c, N = ev.table(res); print('rule', *(ev.LAB[t] for t in ev.CMRG), 'sum', 'repaired/spoiled/changed at 1X 2X 5X 30X', sep='\t')
    for k in c: d = ev.compare(res, 'impg', k); print(k, *(c[k][t] for t in ev.CMRG), sum(c[k].values()), *('/'.join(map(str, d[t])) for t in ev.CMRG), sep='\t')
    ev.log(f'end, haplotypes {dict(N)}')
