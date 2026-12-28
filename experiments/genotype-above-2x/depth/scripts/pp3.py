#!/usr/bin/env python3
"""Point likelihood for the three inputs: smallest set of parameters (eps, weight of the expected reads), reads one by one or the two mates together.
Mates together: a candidate holds the fragment as often as the mate with fewer copies, a candidate that holds one mate counts eps, none eps^2. Usage: pp3.py INPUT PROCESSES"""
import sys, itertools, numpy as np, ev, pp
def group(U, s, z, S):   # fragments with the same two vectors: rows of (a1, a2), people x groups
    o = np.lexsort((z['mate'], z['frag'])); f, a, q = z['frag'][o], z['a'][o], s[o]; first = np.concatenate([[True], f[1:] != f[:-1]]); i = np.flatnonzero(first); n = np.diff(np.concatenate([i, [len(f)]])); a1 = a[i]; a2 = np.where(n > 1, a[np.minimum(i + 1, len(a) - 1)], -1); k = np.where(a2 >= 0, np.minimum(a1, a2) * (len(U) + 1) + np.maximum(a1, a2) + 1, (a1.astype('i8') + len(U) * 2) * (len(U) + 1))
    v, g = np.unique(k, return_inverse=True); r = np.zeros(len(v), int); r[g] = np.arange(len(g)); N = np.zeros((S, len(v))); np.add.at(N, (q[i], g), 1); return a1[r], a2[r], N
def frag_ll(U, a1, a2, N, I, J, eps):
    A = U[a1].astype(float); two = a2 >= 0; B = np.where(two[:, None], U[np.maximum(a2, 0)], A); lo = np.minimum(A, B); one = (A > 0) != (B > 0); P = np.where(lo > 0, lo, np.where(one, eps, np.where(two[:, None], eps * eps, eps))); return N @ np.log(P[:, I] + P[:, J])
def rules(R):
    C, T, O = ev.base(R); tie = ev.order(R, O, T); o = {'impg': ev.pick(C, 1e-10, tie)}; U, s, z = pp.reads(R); lam, n = pp.depth(R); I, J = R.I, R.J; L2 = (R.len[I] + R.len[J]) / 150.; N = np.zeros((len(R.samples), len(U))); np.add.at(N, (s, z['a']), 1); a1, a2, F = group(U, s, z, len(R.samples))
    for eps in (.03, .01, .003, .001):
        A = N @ np.log(U[:, I].astype(float) + U[:, J] + eps); B = frag_ll(U, a1, a2, F, I, J, eps)
        for g in (0, .5, .75, 1): o[f'reads eps{eps} g{g}'] = ev.pick(A - g * lam[:, None] * L2, 1e-9, tie); o[f'mates eps{eps} g{g}'] = ev.pick(B - g * lam[:, None] * L2 / 2, 1e-9, tie); o[f'mates eps{eps} full g{g}'] = ev.pick(B - g * lam[:, None] * L2, 1e-9, tie)
    return o
if __name__ == '__main__':
    inp, n = sys.argv[1], int(sys.argv[2]); ev.log(f'start {inp}'); res = ev.run(inp, ev.CMRG, rules, n); c, N = ev.table(res); print('rule', *(ev.LAB[t] for t in ev.CMRG), 'sum', 'repaired/spoiled/changed at 1X 2X 5X 30X', sep='\t')
    for k in c: d = ev.compare(res, 'impg', k); print(k, *(c[k][t] for t in ev.CMRG), sum(c[k].values()), *('/'.join(map(str, d[t])) for t in ev.CMRG), sep='\t')
    ev.log(f'end, haplotypes {dict(N)}')
