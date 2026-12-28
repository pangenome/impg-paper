#!/usr/bin/env python3
"""SYNG: near ties by the likelihood of reads and of pairs of mates over all syncmers, also the hidden ones. Usage: v10.py PROCESSES in|out"""
import sys, numpy as np, lab, ties as k
from wread import SWords
def variants(R, t):
    if not hasattr(R, 'wd'): R.wd = SWords(R)
    base = R.base(t)[0]; o = []; W = R.wd; L = W.words.sum(0)[None]
    for kind in ('reads', 'pairs'):
        for wc in ((1, .3, .3), (1, 0, 0), (1, 1, 1)):
            S1, S0, S2, S3, n = W.sums(t, kind, wc=wc); r = W.rho(t, kind)[:, None]; a, b, c = S1.sum(0), S0.sum(0), S2.sum(0)
            for e in (.01, .03, .1):
                for q in (.3, .5, .7, .85, 1):
                    S = a + (b * (2 if kind == 'pairs' else 1) + c) * np.log(e) - q * r * L
                    for x in (1e-10, .01, .03, .1, .3, 2) if wc[1] == .3 else (.1,): o.append((f'within {x}: {kind}, part {wc[1]}, e {e}, length x {q}', lab.lex(R, t, base, S, x)))
    return o
if __name__ == '__main__': import v10; w = sys.argv[2]; lab.report(lab.run(v10.variants, ['syng'], int(sys.argv[1]), out=w == 'out'), f'{k.O}/tables/v10.{w}.tsv')
