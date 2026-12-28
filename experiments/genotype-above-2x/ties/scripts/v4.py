#!/usr/bin/env python3
"""Near ties: the pair with the highest read likelihood among the pairs within delta of the highest score of impg. Usage: v4.py PROCESSES INPUT..."""
import sys, numpy as np, lab, ties as k
from reads import Reads
DEL = (1e-10, 1e-3, 3e-3, .01, .03, .1, .3, 2)
def variants(R, t):
    if not hasattr(R, 'rd'): R.rd = Reads(R)
    base = R.base(t)[0]; o = []; L = R.M[:, R.isnode] @ R.length[R.isnode]; LL = (L[R.i] + L[R.j])[None]; d = lab.depth(R, t)[:, None]
    for nm, kw in (('all reads', {}), ('clipped reads x 0.3', dict(wc=(1, .3, .3))), ('clipped reads x 0', dict(wc=(1, 0, 0)))):
        S0, S1, n, b = R.rd.terms(t, **kw); r = d / (b / np.maximum(n, 1))[:, None]
        for e in (.02, .05, .1, .2):
            for q in (0, .25, .5, .75, 1):
                S = S1 + S0 * np.log(e) - q * r * LL
                for x in DEL: o.append((f'within {x}: {nm}, e {e}, length x {q}', lab.lex(R, t, base, S, x)))
    return o
if __name__ == '__main__': import v4; lab.report(lab.run(v4.variants, sys.argv[2:], int(sys.argv[1])), f'{k.O}/tables/v4.tsv')
