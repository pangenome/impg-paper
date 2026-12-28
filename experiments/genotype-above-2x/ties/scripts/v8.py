#!/usr/bin/env python3
"""Limit on what one pattern can say. Reads: a pattern (words with the same copies in every candidate) with y reads and c copies in the pair has ln P(y | reads per word x words x (c + e)), as Poisson or negative binomial, and loses at most C against its best number of copies. Reads without a pattern as before. Pairs of mates add ln(e2) when the two mates fit only on different candidates.
Usage: v8.py PROCESSES in|out INPUT..."""
import sys, numpy as np, lab, ties as k
from wread import Words
def robust(R, W, Y, r, e, q, phi, C):   # people x pairs
    v = ~(W.V == W.V[:, :1]).all(1); V = np.ascontiguousarray(W.V[v]); mx = 2 * V.max(1)
    if not len(V): return np.zeros((len(Y), len(R.i)), 'f4')
    off = np.r_[0, np.cumsum(mx + 1)][:-1].astype('i8'); rep = np.repeat(np.arange(len(V)), mx + 1); c = np.arange(len(rep)) - off[rep]; mu = r * q * (W.pos[v][rep] * (c + e))[None]; y = Y[:, v][:, rep]
    f = y * np.log(mu) - (y + 1 / phi) * np.log1p(phi * mu) if phi else y * np.log(mu) - mu; top = np.maximum.reduceat(f, off, 1)[:, rep]; f = np.logaddexp(f - top, -C) if np.isfinite(C) else f - top
    return lab.patsum(V, off, f.astype('f4'), R.i, R.j)
def variants(R, t):
    if not hasattr(R, 'wd'): R.wd = Words(R)
    base = R.base(t)[0]; o = []; W = R.wd; Y = W.pat(t); r = W.rho(t)[:, None]; S1, S0, _, _, n = W.sums(t, 'reads', impure=True); P1, P0, P2, P3, _ = W.sums(t, 'pairs'); a, b = S1.sum(0), S0.sum(0)
    for e in (.01, .03):
        for q in (.6, .8, 1):
            for phi in (0, .03):
                for C in (np.inf, 40, 20, 10, 5): S = robust(R, W, Y, r, e, q, phi, C) + a + b * np.log(e); [o.append((f'e {e}, q {q}, phi {phi}, limit {C}, mates {j}', lab.lex(R, t, base, S - j * P3, .1))) for j in (0, 1, 3)]
    return o
if __name__ == '__main__': import v8; w = sys.argv[2]; lab.report(lab.run(v8.variants, sys.argv[3:], int(sys.argv[1]), out=w == 'out'), f'{k.O}/tables/v8.{w}.tsv')
