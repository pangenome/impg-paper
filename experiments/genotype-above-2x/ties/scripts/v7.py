#!/usr/bin/env python3
"""Pairs of mates, near ties within 0.1: the number of reads as a Poisson count (factor q on the expected number) or with an unknown yield per group of words (negative binomial, relative variance phi). Usage: v7.py PROCESSES in|out INPUT..."""
import sys, numpy as np, lab, ties as k
from scipy.special import gammaln
from wread import Words
GR = {'one group': [[0, 1, 2, 3, 4, 5]], 'hidden or not': [[0, 1, 2], [3, 4, 5]], 'GC': [[0, 3], [1, 4], [2, 5]], 'GC over 75%': [[0, 1, 3, 4], [2, 5]], 'hidden x GC': [[0], [1], [2], [3], [4], [5]]}
def variants(R, t):
    if not hasattr(R, 'wd'): R.wd = Words(R)
    base = R.base(t)[0]; o = []; W = R.wd; S1, S0, S2, S3, n = W.sums(t, 'pairs'); r = W.rho(t, 'pairs')[:, None]; a, m = S1.sum(0), 2 * S0.sum(0) + S2.sum(0)
    for e in (.01, .05):
        A = a + m * np.log(e)
        for q in (.4, .5, .6, .75, 1): o.append((f'e {e}, Poisson x {q}', lab.lex(R, t, base, A - q * r * W.words.sum(0)[None], .1)))
        for g, G in GR.items():
            for phi in (.003, .01, .03, .1, .3, 1, 10):
                S = A.copy()
                for u in G: Y = n[u].sum(0)[:, None] - S0[u].sum(0) - .5 * S2[u].sum(0); S = S + gammaln(Y + 1 / phi) - (Y + 1 / phi) * np.log(1 / phi + r * W.words[u].sum(0)[None])
                o.append((f'e {e}, {g}, phi {phi}', lab.lex(R, t, base, S, .1)))
        for phi in (.01, .03, .1, .3, 1):   # words without a hidden node keep the Poisson count
            u = [3, 4, 5]; Y = n[u].sum(0)[:, None] - S0[u].sum(0) - .5 * S2[u].sum(0); o.append((f'e {e}, Poisson, hidden words phi {phi}', lab.lex(R, t, base, A - r * W.words[:3].sum(0)[None] + gammaln(Y + 1 / phi) - (Y + 1 / phi) * np.log(1 / phi + r * W.words[u].sum(0)[None]), .1)))
    return o
if __name__ == '__main__': import v7; w = sys.argv[2]; lab.report(lab.run(v7.variants, sys.argv[3:], int(sys.argv[1]), out=w == 'out'), f'{k.O}/tables/v7.{w}.tsv')
