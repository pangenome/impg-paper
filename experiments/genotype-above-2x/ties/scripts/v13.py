#!/usr/bin/env python3
"""A factor A on the ln of the copies in the likelihood of mate pairs, so that a second copy of a sequence is not cheap when the expected number of reads has a factor Q under 1. Usage: v13.py PROCESSES in|out INPUT"""
import sys, numpy as np, lab, ties as k
from wread import Words, SWords
def variants(R, t):
    sy = R.inp == 'syng'
    if not hasattr(R, 'wd'): R.wd = (SWords if sy else Words)(R)
    base = R.base(t)[0]; o = []; W = R.wd; g = W.G // 2; h = np.r_[np.ones(g), np.full(g, .5 if sy else 1)]; pa = 0 if sy else .3; x = lambda a: np.tensordot(h, a, 1)
    S1, S0, S2, S3, n = W.sums(t, 'pairs', wc=(1, pa, pa)); r = W.rho(t, 'pairs')[:, None]; a1, m, L = x(S1), x(2 * S0 + S2), x(W.words)[None]
    for e in (.01, .02, .03, .05, .1):
        for A in (.4, .5, .6, .7, .8, .9, 1):
            for q in (.3, .4, .5, .6, .7, .8, .9, 1):
                if q <= A + .11: S = A * a1 + m * np.log(e) - q * r * L; o.append((f'e {e}, ln copies x {A}, length x {q}', lab.lex(R, t, base, S, 2 if sy else .1)))
    return o
if __name__ == '__main__': import v13; w, i = sys.argv[2:4]; lab.report(lab.run(v13.variants, [i], int(sys.argv[1]), out=w == 'out'), f'{k.O}/tables/v13.{i}.{w}.tsv')
