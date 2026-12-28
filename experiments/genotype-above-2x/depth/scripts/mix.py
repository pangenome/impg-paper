#!/usr/bin/env python3
"""Variants of the likelihood with both mates, all with the call that has the most expected right haplotypes (tau 1): weight of a fragment by the edits of its best place, expected reads only where the recruitment can find them, limit on the copies.
Usage: mix.py INPUT PROCESSES [loo]"""
import sys, itertools, numpy as np, numba as nb, ev, pp, pp3, post, nbin
def frags(R, U, s, z):   # one row per fragment: person, vectors of the two mates, edits of the two mates
    o = np.lexsort((z['mate'], z['frag'])); f, a, q, e = z['frag'][o], z['a'][o], s[o], z['e'][o].astype(int); i = np.flatnonzero(np.concatenate([[True], f[1:] != f[:-1]])); n = np.diff(np.concatenate([i, [len(f)]])); j = np.minimum(i + 1, len(f) - 1); return q[i], a[i], np.where(n > 1, a[j], -1), e[i], np.where(n > 1, e[j], -1)
def collapse(fr, w, S, nu):   # people x groups of fragments with the same two vectors, weighted
    q, a1, a2, e1, e2 = fr; k = np.where(a2 >= 0, np.minimum(a1, a2).astype('i8') * (nu + 1) + np.maximum(a1, a2) + 1, (a1.astype('i8') + 2 * nu) * (nu + 1)); v, r, g = np.unique(k, return_index=True, return_inverse=True); N = np.zeros((S, len(v))); np.add.at(N, (q, g), w); return a1[r], a2[r], N
def ll(U, a1, a2, N, I, J, eps, cap=255):
    A = np.minimum(U[a1].astype(float), cap); two = a2 >= 0; B = np.where(two[:, None], np.minimum(U[np.maximum(a2, 0)], cap), A); lo = np.minimum(A, B); one = (A > 0) != (B > 0); P = np.where(lo > 0, lo, np.where(one, eps, np.where(two[:, None], eps * eps, eps))); return N @ np.log(P[:, I] + P[:, J])
def finish(R, res_fn, loo):
    pass
def rules(R, loo=False):
    U, s, z = pp.reads(R); lam, n = pp.depth(R); I, J = R.I, R.J; S = len(R.samples); fr = frags(R, U, s, z); sim = post.near(R); o = {}; H = np.load(f'{ev.D}/cache/tlen/{R.inp}/{R.region}.npz')['H'].astype(float); e1, e2 = fr[3], fr[4]; L2 = (R.len[I] + R.len[J]) / 300.
    bad = None
    if loo: who = np.array([x.split('#')[0] for x in R.names]); bad = np.array([(who[I] == p) | (who[J] == p) for p in R.samples])
    def call(LL): LL = LL.copy(); LL[bad] = -1e9 if loo else 0; return post.expected(LL, I, J, sim, 1., 15.)
    if bad is None: bad = np.zeros((S, len(I)), bool); call = lambda LL: post.expected(LL, I, J, sim, 1., 15.)
    tot = np.maximum(e1, 0) + np.maximum(e2, 0); mx = np.maximum(e1, e2); T = {(m, u): (H[:, m:].sum((1, 2)) + u * H[:, :m].sum((1, 2))) for m, u in ((3, .1), (3, .3), (5, .1), (5, .3))}
    W = {'all': np.ones(len(e1)), 'max<=3': (mx <= 3) * 1., 'max<=6': (mx <= 6) * 1., 'max<=10': (mx <= 10) * 1., '1/(1+max/3)': 1 / (1 + mx / 3), '1/(1+max/10)': 1 / (1 + mx / 10), '.9^sum': .9 ** tot, '.8^sum': .8 ** tot, 'max>6: .3': np.where(mx > 6, .3, 1)}
    for name, w in W.items():
        a1, a2, N = collapse(fr, w, S, len(U))
        for eps in (.01, .003):
            B = ll(U, a1, a2, N, I, J, eps); o[f'{name} eps{eps} length'] = call(B - .75 * lam[:, None] * L2)
            if name in ('all', 'max<=6', '1/(1+max/10)'):
                for k, t in T.items(): o[f'{name} eps{eps} starts m{k[0] * 10 - 9} u{k[1]}'] = call(B - .75 * lam[:, None] * (t[I] + t[J]) / 300)
    a1, a2, N = collapse(fr, W['all'], S, len(U)); M = R.M[:, R.isnode].astype(float); L = R.length[R.isnode].astype(float); hi = M.max(0) > 1
    for cap in (1, 2, 4, 8, 16):   # copies above the limit give no further evidence, neither as reads nor as expected reads
        B = ll(U, a1, a2, N, I, J, .01, cap); t = (np.minimum(M, cap) * L).sum(1); o[f'copies up to {cap}'] = call(B - .75 * lam[:, None] * (t[I] + t[J]) / 300)
    return o
if __name__ == '__main__':
    inp, n = sys.argv[1], int(sys.argv[2]); ev.log(f'start {inp}'); res = ev.run(inp, ev.CMRG, rules, n, loo=len(sys.argv) > 3); c, N = ev.table(res); r0 = 'all eps0.01 length'; print('rule', *(ev.LAB[t] for t in ev.CMRG), 'sum', f'repaired/spoiled/changed against {r0} at 1X 2X 5X 30X', sep='\t')
    for k in c: d = ev.compare(res, r0, k); print(k, *(c[k][t] for t in ev.CMRG), sum(c[k].values()), *('/'.join(map(str, d[t])) for t in ev.CMRG), sep='\t')
    ev.log(f'end, haplotypes {dict(N)}')
