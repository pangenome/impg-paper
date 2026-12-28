#!/usr/bin/env python3
"""Sequence that GRCh38 lacks says little about the person: weight w for the fragments that lie there, share u for the expected reads there. Usage: leff3.py INPUT PROCESSES [loo]"""
import sys, itertools, numpy as np, ev, lik
def rules(R, loo=False):
    U, *fr = lik.frags(R); S = len(R.samples); I, J = R.I, R.J; bad = lik.out(R, loo); s = lik.near(R); rho = lik.rho(R)[:, None]; L = np.load(f'{ev.D}/cache/kmer/{R.inp}/{R.region}.npz')['lost'].astype(float); f = lik.lost(R); e = lik.eps(1, R.inp); o = {}; A1 = lik.loglik(lik.groups(U, fr, S, (~f).astype('f4')), I, J, *e); A2 = lik.loglik(lik.groups(U, fr, S, f.astype('f4')), I, J, *e); R.nlost = f.sum(), len(f)
    for w, u in itertools.product((1, .5, .3, .2, .1, .05, 0), (1, .3, .1, 0)): l = R.len - (1 - u) * L; LL = A1 + w * A2 - .75 * rho * (l[I] + l[J]) / 2; LL[bad] = -1e9; o[f'fragments x{w} expected x{u}'] = lik.expected(LL, I, J, s, 1., 12., .03)[0]
    return o
if __name__ == '__main__': inp, n = sys.argv[1], int(sys.argv[2]); ev.log(f'start {sys.argv[1:]}'); lik.report(ev.run(inp, ev.CMRG, rules, n, loo='loo' in sys.argv), 'fragments x1 expected x1')
