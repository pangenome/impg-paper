#!/usr/bin/env python3
"""Likelihood of mate pairs with one factor e for reads without and one for reads with hidden features, a weight for the reads and words with hidden features, and a factor when the two mates fit only on different candidates.
Usage: v11.py PROCESSES in|out INPUT"""
import sys, numpy as np, lab, ties as k
from wread import Words, SWords
def variants(R, t):
    sy = R.inp == 'syng'
    if not hasattr(R, 'wd'): R.wd = (SWords if sy else Words)(R)
    base = R.base(t)[0]; o = []; W = R.wd; g = W.G // 2; f = lambda a: (a[:g].sum(0), a[g:].sum(0)); L0, L1 = f(W.words); D = 2 if sy else .1
    for pa in (0, .3) if sy else (.3,):
        S1, S0, S2, S3, n = W.sums(t, 'pairs', wc=(1, pa, pa)); r = W.rho(t, 'pairs')[:, None]; (a0, a1), (m0, m1) = f(S1), f(2 * S0 + S2)
        for e in (.01, .03):
            for e1 in (.01, .03, .1, .3, 1):
                for w1 in (1, .5, .25):
                    for q in (.5, .7):
                        S = a0 + w1 * a1 + m0 * np.log(e) + w1 * m1 * np.log(e1) - q * r * (L0 + w1 * L1); [o.append((f'part {pa}, e {e}, e hidden {e1}, weight hidden {w1}, length x {q}, mates {j}', lab.lex(R, t, base, S - j * S3, D))) for j in ((0, 1, 2) if w1 == 1 else (0,))]
    return o
if __name__ == '__main__': import v11; w, i = sys.argv[2:4]; lab.report(lab.run(v11.variants, [i], int(sys.argv[1]), out=w == 'out'), f'{k.O}/tables/v11.{i}.{w}.tsv')
