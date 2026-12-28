#!/usr/bin/env python3
"""Outlier part per fragment: a pair that holds one mate gets e1, a pair that holds none gets e0, both can grow with the edits of the fragment's best place.
Usage: eps.py INPUT PROCESSES [loo]"""
import sys, itertools, numpy as np, ev, pp, pp3, post, mix
BIN = np.array([0, 1, 2, 3, 5, 8, 12, 20]); MID = np.array([0, 1, 2, 3.5, 6, 9.5, 15, 22])   # edits of the worse mate
def groups(fr, S, nu, by=True):   # fragments with the same two vectors and the same bin of edits
    q, a1, a2, e1, e2 = fr; b = np.searchsorted(BIN, np.maximum(e1, e2), side='right') - 1 if by else np.zeros(len(q), int); lo = np.where(a2 >= 0, np.minimum(a1, a2), a1); hi = np.where(a2 >= 0, np.maximum(a1, a2), nu); v, r, g = np.unique((lo.astype('i8') * (nu + 1) + hi) * 8 + b, return_index=True, return_inverse=True); N = np.zeros((S, len(v))); np.add.at(N, (q, g.ravel()), 1); return lo[r], np.where(hi[r] == nu, -1, hi[r]), b[r], N
def ll(U, G, I, J, e1, e0):   # e1, e0 by bin of edits; a fragment with one mate in the file counts as both or none
    a1, a2, b, N = G; A = U[a1].astype(float); two = (a2 >= 0)[:, None]; B = np.where(two, U[np.maximum(a2, 0)], A); lo = np.minimum(A, B); hi = np.maximum(A, B); out = np.zeros((len(N), len(I)))
    for s in range(0, len(a1), 4000):   # best of the two sequences for the fragment, the outlier part is added once per pair
        t = slice(s, s + 4000); P = lo[t][:, I] + lo[t][:, J]; o = (hi[t][:, I] > 0) | (hi[t][:, J] > 0); x1 = e1[b[t]][:, None]; x0 = e0[b[t]][:, None]; out += N[:, t] @ np.log(P + np.where(o, x1, 0) + x0)
    return out
def rules(R, loo=False):
    U, s, z = pp.reads(R); lam, n = pp.depth(R); I, J = R.I, R.J; S = len(R.samples); fr = mix.frags(R, U, s, z); sim = post.near(R); o = {}; L2 = .75 * lam[:, None] * (R.len[I] + R.len[J]) / 300.; bad = np.zeros((S, len(I)), bool)
    if loo: who = np.array([x.split('#')[0] for x in R.names]); bad = np.array([(who[I] == p) | (who[J] == p) for p in R.samples])
    def call(LL): LL = LL - L2; LL[bad] = -1e9; return post.expected(LL, I, J, sim, 1., 12.)
    a1, a2, N = mix.collapse(fr, np.ones(len(fr[0])), S, len(U)); o['before: eps .01, .01^2'] = call(mix.ll(U, a1, a2, N, I, J, .01)); G = groups(fr, S, len(U)); one = np.ones(8)
    for a, b in ((.01, .001), (.01, .003), (.003, .001), (.003, .0003), (.001, .0003), (.001, .001)): o[f'one mate {a}, none {b}'] = call(ll(U, G, I, J, a * one, b * one))
    for k in (1, .3, .1, .03): o[f'by edits x{k}'] = call(ll(U, G, I, J, k * .003 * (1 + 3 * MID), k * .001 * (1 + 1.5 * MID)))
    for k in (.3, .1): o[f'by edits x{k}, none x.3'] = call(ll(U, G, I, J, k * .003 * (1 + 3 * MID), .3 * k * .001 * (1 + 1.5 * MID)))
    return o
if __name__ == '__main__':
    inp, n = sys.argv[1], int(sys.argv[2]); ev.log(f'start {inp}'); res = ev.run(inp, ev.CMRG, rules, n, loo=len(sys.argv) > 3); c, N = ev.table(res); r0 = 'before: eps .01, .01^2'; print('rule', *(ev.LAB[t] for t in ev.CMRG), 'sum', f'repaired/spoiled/changed against {r0} at 1X 2X 5X 30X', sep='\t')
    for k in c: d = ev.compare(res, r0, k); print(k, *(c[k][t] for t in ev.CMRG), sum(c[k].values()), *('/'.join(map(str, d[t])) for t in ev.CMRG), sep='\t')
    ev.log(f'end, haplotypes {dict(N)}')
