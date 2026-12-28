#!/usr/bin/env python3
"""Near ties with the read likelihood: which reads matter (with or without hidden nodes), people in the panel (in) or without their own sequences (out). Usage: v5.py PROCESSES in|out INPUT..."""
import sys, numpy as np, lab, ties as k
from reads import Reads
DEL = (1e-10, .01, .03, .1, .3, 2)
def variants(R, t):
    if not hasattr(R, 'rd'): R.rd = Reads(R)
    base = R.base(t)[0]; o = []; L = R.M[:, R.isnode] @ R.length[R.isnode]; LL = (L[R.i] + L[R.j])[None]; d = lab.depth(R, t)[:, None]
    for nm, kw in (('all', {}), ('no hidden node', dict(wh=(1, 0, 0))), ('some hidden nodes', dict(wh=(0, 1, 1)))):
        S0, S1, n, b = R.rd.terms(t, wc=(1, .3, .3), **kw); r = d / (b / np.maximum(n, 1))[:, None]
        for e in (.02, .05, .1, .2):
            for q in (0, .25, .5, .75, 1):
                S = S1 + S0 * np.log(e) - q * r * LL
                for x in DEL: o.append((f'within {x}: reads {nm}, e {e}, length x {q}', lab.lex(R, t, base, S, x)))
    return o
if __name__ == '__main__': import v5; w = sys.argv[2]; lab.report(lab.run(v5.variants, sys.argv[3:], int(sys.argv[1]), out=w == 'out'), f'{k.O}/tables/v5.{w}.tsv')
