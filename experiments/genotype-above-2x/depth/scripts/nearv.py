#!/usr/bin/env python3
"""A candidate that holds a mate with one more edit than its best place (5 to 9 points less) costs less than a candidate that does not hold it. Usage: nearv.py INPUT PROCESSES [loo]"""
import sys, numpy as np, numba as nb, ev, lik
def frags(R):   # as lik.frags, with the vectors of the near places
    z = np.load(f'{ev.D}/cache/reads/{R.inp}/{R.test}/{R.region}.npz'); S = [str(s) for s in np.load(f'{ev.G}/feat/{R.inp}/{R.test}/{R.region}.npz')['samples']]; at = np.full(256, -1); at[[S.index(s) for s in R.samples]] = np.arange(len(R.samples)); s = at[z['s']]; k = np.flatnonzero(s >= 0); k = k[np.lexsort((z['mate'][k], z['frag'][k]))]
    f = z['frag'][k]; i = np.flatnonzero(np.diff(f, prepend=-1)); two = np.diff(np.append(i, len(f))) > 1; j = np.where(two, i + 1, i); a, b, e = z['a'][k], z['b'][k], z['e'][k].astype(int); return z['U'], s[k][i], np.stack([a[i], a[j], b[i], b[j], np.searchsorted(lik.BIN, np.maximum(e[i], e[j]), side='right') - 1], 1)
@nb.njit(cache=True, fastmath=True)
def kernel(lo, rk, b, N, I, J, T):   # rank of the outlier part: 0 no mate, 1 both near, 2 one fits, 3 one fits and the other is near
    o = np.zeros((N.shape[0], len(I)))
    for p in range(len(I)):
        x, y, u, v = lo[I[p]], lo[J[p]], rk[I[p]], rk[J[p]]
        for g in range(lo.shape[1]):
            t = T[b[g], max(u[g], v[g]), np.int64(x[g]) + y[g]]
            for s in range(N.shape[0]): o[s, p] += N[s, g] * t
    return o
def rules(R, loo=False):
    U, q, F = frags(R); I, J = R.I, R.J; bad = lik.out(R, loo); s = lik.near(R); l = R.len - .9 * np.load(f'{ev.D}/cache/kmer/{R.inp}/{R.region}.npz')['lost']; L = .75 * lik.rho(R)[:, None] * (l[I] + l[J]) / 2; e1, e0 = lik.eps(1); o = {}
    v, g = np.unique(F, axis=0, return_inverse=True); N = np.zeros((len(R.samples), len(v))); np.add.at(N, (q, g.ravel()), 1); A, B, C, D = (U[v[:, i]] for i in range(4)); lo = np.minimum(A, B); a, b = A > 0, B > 0; c, d = (C > 0) & ~a, (D > 0) & ~b; rk = np.select([(a & d) | (b & c), a ^ b, c & d], [3, 2, 1], 0).astype('u1'); tell = (lo != lo[:, :1]).any(1) | (rk != rk[:, :1]).any(1)
    args = [np.ascontiguousarray(x[tell].T) for x in (lo, rk)] + [v[tell, 4], np.ascontiguousarray(N[:, tell]), I, J]
    for n1, n2 in ((0, 0), (.003, 0), (.01, 0), (.01, .001), (.03, .001), (.03, .003), (.1, .003)):
        T = np.log(np.arange(511.)[None, None] + np.stack([0 * e1, 0 * e1 + n2, e1, e1 + n1], 1)[:, :, None] + e0[:, None, None]); LL = kernel(*args, T) - L; LL[bad] = -1e9; o[f'near: one mate +{n1}, both {n2}'] = lik.expected(LL, I, J, s, 1., 12., .03)[0]
    return o
if __name__ == '__main__': inp, n = sys.argv[1], int(sys.argv[2]); ev.log(f'start {sys.argv[1:]}'); lik.report(ev.run(inp, ev.CMRG, rules, n, loo='loo' in sys.argv), 'near: one mate +0, both 0')
