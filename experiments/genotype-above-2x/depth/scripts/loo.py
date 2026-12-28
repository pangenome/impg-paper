#!/usr/bin/env python3
"""The same tests with the two sequences of the person left out of the candidates (tune regions): a stand-in for people who are not in the panel. The reads were aligned with the full panel, so this is only a rough copy of that case.
Usage: loo.py INPUT PROCESSES"""
import sys, numpy as np, ev, pp, pp3, post
def rules(R):
    U, s, z = pp.reads(R); lam, n = pp.depth(R); I, J = R.I, R.J; L2 = (R.len[I] + R.len[J]) / 150.; a1, a2, F = pp3.group(U, s, z, len(R.samples)); sim = post.near(R); who = np.array([x.split('#')[0] for x in R.names]); S = len(R.samples); o = {}; bad = np.zeros((S, len(I)), bool)
    for q, p in enumerate(R.samples): m = who == p; bad[q] = m[I] | m[J]
    Cs = np.full((S, len(I)), -1.)
    for q, p in enumerate(R.samples):   # cosine of impg on the candidates that are left
        m = np.flatnonzero(who != p); k = R.kept & (R.M[m] > 0).any(0); M = R.M[np.ix_(m, k)].astype(float); w = ev.weights(M); at = np.full(len(who), -1); at[m] = np.arange(len(m)); g = ~bad[q]; x = R.X[q:q + 1, k]
        if not (x * w).any(): w = np.ones(len(w))
        Cs[q, g] = ev.cosine(M, x, w, at[I[g]], at[J[g]])[0][0]
    o['impg'] = ev.pick(Cs, 1e-10, ev.order(R, *[np.ones((S, len(R.names))), np.zeros((S, len(I)))]) if R.inp == 'syng' else None); o['best possible'] = np.where(bad, -1, R.good).argmax(1)
    for eps in (.1, .03, .01, .001):
        B = pp3.frag_ll(U, a1, a2, F, I, J, eps); B[bad] = -1e9
        for g in (0, .5, .75, 1): LL = B - g * lam[:, None] * L2 / 2; o[f'eps{eps} g{g} highest'] = ev.pick(LL, 1e-9); o[f'eps{eps} g{g} expected'] = post.expected(LL, I, J, sim, 1., 15.)
    return o
if __name__ == '__main__':
    inp, n = sys.argv[1], int(sys.argv[2]); ev.log(f'start {inp}'); res = ev.run(inp, ev.CMRG, rules, n); c, N = ev.table(res); print('rule', *(ev.LAB[t] for t in ev.CMRG), 'sum', 'repaired/spoiled/changed at 1X 2X 5X 30X', sep='\t')
    for k in c: d = ev.compare(res, 'impg', k); print(k, *(c[k][t] for t in ev.CMRG), sum(c[k].values()), *('/'.join(map(str, d[t])) for t in ev.CMRG), sep='\t')
    ev.log(f'end, haplotypes {dict(N)}')
