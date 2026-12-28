#!/usr/bin/env python3
"""Reads whose mate is not among the reads of the region (single: no mate in the files, lone: the mate has no alignment). How often the true pair holds them (30X, truth only to look), and calls with a weight w or an outlier part k times larger for them.
Usage: single.py fit|calls INPUT PROCESSES [loo]"""
import sys, numpy as np, ev, lik
from concurrent.futures import ProcessPoolExecutor
NAME = ('both mates', 'lone mate', 'single read')
def frags(R):   # as lik.frags, with the class of every fragment
    src = 'syngk' if R.inp == 'syng' else R.inp + '.all'; z = np.load(f'{ev.D}/cache/reads/{src}/{R.test}/{R.region}.npz'); U, *fr = lik.frags(R, src); S = [str(s) for s in np.load(f'{ev.G}/feat/{R.inp}/{R.test}/{R.region}.npz')['samples']]; k = np.isin(z['s'], [S.index(s) for s in R.samples]) & ((z['a'] > 0) | (R.inp != 'syng')); f, m = z['frag'][k], z['mate'][k]; f = f[np.lexsort((m, f))]; m = m[np.lexsort((m, z['frag'][k]))]; first = np.flatnonzero(np.diff(f, prepend=-1)); assert len(first) == len(fr[0]); return U, fr, np.where(fr[2] >= 0, 0, np.where(m[first] > 0, 1, 2))
def one(a):
    inp, r = a; R = ev.load(inp, 'cmrg-hprc', r); U, (q, a1, a2, e1, e2, _), c = frags(R); T = np.array([[R.q[:, x].argmax() for x in p] for p in R.truth]); B = np.where(a2 >= 0, a2, a1); o = np.zeros((3, 8, 3), 'i8'); b = np.searchsorted(lik.BIN, np.maximum(e1, e2), side='right') - 1; tell = ~((U[a1] == U[a1][:, :1]).all(1) & (U[B] == U[B][:, :1]).all(1)); f = np.maximum(*[(U[a1, T[q, h]] > 0).astype(int) + (U[B, T[q, h]] > 0) for h in (0, 1)])
    for v, k in enumerate((np.ones(len(q), bool), tell, tell & (f < 2))): np.add.at(o[:, :, v], (c[k], b[k]), 1)
    return o
def rules(R, loo):
    U, fr, c = frags(R); S = len(R.samples); I, J = R.I, R.J; bad = lik.out(R, loo); s = lik.near(R); L = lik.rho(R)[:, None] * (R.len[I] + R.len[J]) / 2; o = {}
    def ll(cl, k): m = c == cl; return lik.loglik(lik.groups(U, [x[m] for x in fr], S), I, J, *lik.eps(k, R.inp)) if m.any() else np.zeros((S, len(I)))
    A = ll(0, 1); one1, two1 = {k: ll(1, k) for k in (1, 10)}, {k: ll(2, k) for k in (1, 10, 30)}
    def call(n, LL): LL = LL.copy(); LL[bad] = -1e9; o[n] = lik.expected(LL, I, J, s, 1., 12., .03)[0]
    call('all as fragments', A + one1[1] + two1[1] - .75 * L)
    for w in (0, .3, .5): call(f'single w{w}', A + one1[1] + w * two1[1] - .75 * L)
    for k in (10, 30): call(f'single k{k}', A + one1[1] + two1[k] - .75 * L)
    for w in (0, .5): call(f'single and lone w{w}', A + w * (one1[1] + two1[1]) - .75 * L)
    call('single and lone k10', A + one1[10] + two1[10] - .75 * L); call('single k10 w0.5', A + one1[1] + .5 * two1[10] - .75 * L)
    for g in (.5, .65, .9): call(f'single w0 g{g}', A + one1[1] - g * L)
    return o
if __name__ == '__main__':
    what, inp, n = sys.argv[1], sys.argv[2], int(sys.argv[3]); loo = 'loo' in sys.argv; ev.log(f'start {sys.argv[1:]}')
    if what == 'calls': lik.report(ev.run(inp, ev.CMRG, rules, n, loo=loo), 'all as fragments'); sys.exit()
    P = ev.harness.part('cmrg-hprc')
    with ProcessPoolExecutor(n) as ex: O = sum(ex.map(one, [(inp, r) for r in P if P[r] == 'tune']))
    print('input', 'fragment', 'edits from', 'fragments', 'that tell candidates apart', 'of these not on the true pair', 'share', sep='\t')
    for c in range(3):
        for b in list(range(8)) + [slice(None)]: x = O[c, b] if isinstance(b, int) else O[c].sum(0); print(inp, NAME[c], lik.BIN[b] if isinstance(b, int) else 'all', *x, f'{x[2] / max(x[1], 1):.4f}', sep='\t')
    ev.log('end')
