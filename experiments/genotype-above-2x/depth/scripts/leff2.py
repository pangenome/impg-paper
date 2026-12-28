#!/usr/bin/env python3
"""Expected reads with share u at the starts that the recruitment cannot find (kmer.py). Usage: leff2.py INPUT PROCESSES [loo]"""
import sys, numpy as np, ev, lik
def rules(R, loo=False):
    U, *fr = lik.frags(R); S = len(R.samples); I, J = R.I, R.J; bad = lik.out(R, loo); s = lik.near(R); A = lik.loglik(lik.groups(U, fr, S), I, J, *lik.eps(1, R.inp)); rho = lik.rho(R)[:, None]; lost = np.load(f'{ev.D}/cache/kmer/{R.inp}/{R.region}.npz')['lost'].astype(float); o = {}
    for g in (.75, 1):
        for u in (1, .5, .3, .1, 0): l = R.len - (1 - u) * lost; LL = A - g * rho * (l[I] + l[J]) / 2; LL[bad] = -1e9; o[f'g{g} share {u}'] = lik.expected(LL, I, J, s, 1., 12., .03)[0]
    return o
if __name__ == '__main__': inp, n = sys.argv[1], int(sys.argv[2]); ev.log(f'start {sys.argv[1:]}'); lik.report(ev.run(inp, ev.CMRG, rules, n, loo='loo' in sys.argv), 'g0.75 share 1')
