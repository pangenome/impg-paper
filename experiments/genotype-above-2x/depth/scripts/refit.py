#!/usr/bin/env python3
"""Outlier part as measured by fit.py without the single reads: e1 = a (1 + b E) when a mate fits, e0 = c (1 + d E). Usage: refit.py INPUT PROCESSES [loo] [more]"""
import sys, numpy as np, ev, lik
SETS = (((.003, 3, .001, 1.5), (.003, 3, .0003, 4), (.003, 3, .0003, 1.5), (.003, 3, .001, 4), (.003, 3, .003, 1.5), (.003, 3, .0001, 12), (.001, 9, .0003, 4), (.01, 1, .0003, 4), (.01, 1, .001, 1.5)),   # first look
        ((.003, 3, .001, 1.5), (.003, 3, .01, 1.5), (.003, 3, .01, .5), (.003, 3, .003, 4), (.01, 1, .003, 1.5), (.01, 1, .01, .5), (.01, 3, .003, 1.5), (.01, 3, .003, 4), (.03, .3, .003, 1.5), (.03, .3, .01, .5)))   # larger ones
def rules(R, loo=False, more=0):
    U, *fr = lik.frags(R); S = len(R.samples); I, J = R.I, R.J; bad = lik.out(R, loo); s = lik.near(R); G = lik.groups(U, fr, S); q = np.load(f'{ev.D}/cache/lost/{R.inp}/cmrg-hprc/{R.region}.npz'); l = R.len - .9 * q['lost']; L = .75 * lik.rho(R)[:, None] * (l[I] + l[J]) / 2; o = {}
    for a, b, c, d in SETS[more]:
        LL = lik.loglik(G, I, J, a * (1 + b * lik.MID), c * (1 + d * lik.MID)) - L; LL[bad] = -1e9; o[f'one mate {a}(1+{b}E) none {c}(1+{d}E)'] = lik.expected(LL, I, J, s, 1., 12., .03)[0]
    return o
if __name__ == '__main__': inp, n = sys.argv[1], int(sys.argv[2]); ev.log(f'start {sys.argv[1:]}'); lik.report(ev.run(inp, ev.CMRG, rules, n, loo='loo' in sys.argv, more=int('more' in sys.argv)), 'one mate 0.003(1+3E) none 0.001(1+1.5E)')
