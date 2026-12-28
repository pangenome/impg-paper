#!/usr/bin/env python3
"""Ties decided by the read likelihood. Usage: v3.py PROCESSES INPUT..."""
import sys, numpy as np, lab, ties as k
from reads import Reads
def variants(R, t):
    if not hasattr(R, 'rd'): R.rd = Reads(R)
    base = R.base(t)[0]; o = []; L = R.M[:, R.isnode] @ R.length[R.isnode]; LL = (L[R.i] + L[R.j])[None]; d = lab.depth(R, t)[:, None]; he = R.cos(t, ~R.kept & ~R.isnode, key='he')[0]; o.append(('ties: cosine hidden edges', lab.lex(R, t, base, he)))
    for nm, kw in (('all reads', {}), ('reads with at most 3 edits', dict(we=(1, 1, 1, 1, 0, 0, 0))), ('reads without edits', dict(we=(1, 0, 0, 0, 0, 0, 0))), ('reads aligned over 95%', dict(wc=(1, 0, 0)))):
        S0, S1, n, b = R.rd.terms(t, **kw); r = d / (b / np.maximum(n, 1))[:, None]
        for e in (.001, .01, .05, .2):
            for q in (0, .5, .8, 1, 1.2): o.append((f'ties: {nm}, e {e}, length x {q}', lab.lex(R, t, base, S1 + S0 * np.log(e) - q * r * LL)))
            o.append((f'ties: {nm}, e {e}, depth of the pair', lab.lex(R, t, base, S1 + S0 * np.log(e) - n[:, None] * np.log(LL))))
    S0, S1, n, b = R.rd.terms(t); r = d / (b / np.maximum(n, 1))[:, None]
    for e in (.01, .05): o.append((f'read likelihood alone, e {e}', R.pick(S1 + S0 * np.log(e) - r * LL, R.prior(t), 1e-6)))
    return o
if __name__ == '__main__': import v3; lab.report(lab.run(v3.variants, sys.argv[2:], int(sys.argv[1])), f'{k.O}/tables/v3.tsv')
