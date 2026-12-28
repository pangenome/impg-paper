#!/usr/bin/env python3
"""Mixtures. (a) Counts only: a soft mask as first score, near ties by the cosine of the hidden or of all edges. (b) The soft mask as first score and the likelihood of mate pairs as second. (c) The sum of the likelihood and C x mate pairs x ln(cosine).
Usage: v12.py PROCESSES in|out INPUT"""
import sys, numpy as np, lab, ties as k
from v9 import ends, weights
from wread import Words
def variants(R, t):
    if not hasattr(R, 'ends'): R.ends = ends(R); R.cx = np.load(f'{k.O}/data/complexity/{R.inp}/{R.r}.npy').astype('f8'); R.wd = Words(R)
    nn, e = R.ends; al = R.car > 0; o = []; low, cop = R.low, R.copy; W = R.wd; first = {'mask of impg': R.base(t)[0]}
    for p in (4, 8, 16): u = weights(R, R.cx ** p); u[:nn][low | cop] = 0; first[f'edges complexity ^ {p}'] = R.cos(t, al & (u > 0), R.w * u, key=f'q{p}')[0]; v = weights(R, np.where(low | cop, np.maximum(R.cx ** p, .03), 1)); v[:nn][low | cop] = 0; first[f'edges complexity ^ {p}, at least 0.03'] = R.cos(t, al & (v > 0), R.w * v, key=f'qq{p}')[0]
    second = {'hidden edges': R.cos(t, al & ~R.kept & ~R.isnode, key='he')[0], 'all edges': R.cos(t, al & ~R.isnode, key='ae')[0], 'all nodes and edges': R.cos(t, al, key='al')[0]}
    for a, x in first.items():
        for d in (1e-10, 1e-4, 1e-3, 3e-3, 1e-2, 3e-2): [o.append((f'counts: {a}, within {d} by {b}', lab.lex(R, t, x, y, d))) for b, y in second.items()]
    S1, S0, S2, S3, n = W.sums(t, 'pairs'); r = W.rho(t, 'pairs')[:, None]; N = n.sum(0)[:, None]
    for ee, q in ((.01, .5), (.03, .5), (.05, .6)):
        S = S1.sum(0) + (2 * S0.sum(0) + S2.sum(0)) * np.log(ee) - q * r * W.words.sum(0)[None]
        for a, x in first.items():
            for d in (.03, .05, .1, .2, 2): o.append((f'reads: {a}, within {d}, e {ee}, length x {q}', lab.lex(R, t, x, S, d)))
            for c in (.003, .01, .03, .1, .3): o.append((f'sum: {a}, C {c}, e {ee}, length x {q}', lab.lex(R, t, x, S + c * N * np.log(np.maximum(np.where(np.isfinite(x), x, 0), 1e-3)), 2)))
    return o
if __name__ == '__main__': import v12; w, i = sys.argv[2:4]; lab.report(lab.run(v12.variants, [i], int(sys.argv[1]), out=w == 'out'), f'{k.O}/tables/v12.{i}.{w}.tsv')
