#!/usr/bin/env python3
"""Likelihood from words, single reads against pairs of mates, near ties within 0.1. Usage: v6.py PROCESSES in|out INPUT..."""
import sys, numpy as np, lab, ties as k
from wread import Words
def variants(R, t):
    if not hasattr(R, 'wd'): R.wd = Words(R)
    base = R.base(t)[0]; o = []; W = R.wd; L = W.words.sum(0)[None]
    for kind in ('reads', 'pairs'):
        S1, S0, S2, S3, n = W.sums(t, kind); r = W.rho(t, kind)[:, None]; a, b, c = S1.sum(0), S0.sum(0), S2.sum(0)
        for e in (.005, .01, .02, .05, .1, .2):
            for q in (.5, .75, 1):
                S = a + (b * (2 if kind == 'pairs' else 1) + c) * np.log(e) - q * r * L
                for x in (.1,) if q != 1 else (.1, 2): o.append((f'within {x}: {kind}, e {e}, length x {q}', lab.lex(R, t, base, S, x)))
    return o
if __name__ == '__main__': import v6; w = sys.argv[2]; lab.report(lab.run(v6.variants, sys.argv[3:], int(sys.argv[1]), out=w == 'out'), f'{k.O}/tables/v6.{w}.tsv')
