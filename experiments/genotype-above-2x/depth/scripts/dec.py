#!/usr/bin/env python3
"""From the likelihood to a call: tau (how much the likelihood is trusted), delta (calls that are as good as the best), size of the outlier part. Usage: dec.py INPUT PROCESSES [loo] [SOURCE of the reads]"""
import sys, itertools, numpy as np, ev, lik
def rules(R, loo, src):
    U, *fr = lik.frags(R, src); S = len(R.samples); G = lik.groups(U, fr, S); I, J = R.I, R.J; L = lik.rho(R)[:, None] * (R.len[I] + R.len[J]) / 2; s = lik.near(R); bad = lik.out(R, loo); o = {}
    for k in (1, .3, .1):
        A = lik.loglik(G, I, J, *lik.eps(k, R.inp))
        for g in (0, .5, .75, 1):
            LL = A - g * L; LL[bad] = -1e9; o[f'x{k} g{g} highest'] = ev.pick(LL, 1e-9)
            for tau, d in itertools.product((.5, .7, 1, 1.4), (1e-6, .01, .03, .1)) if g == .75 else ((.7, .01), (1, .01), (1, .03)): o[f'x{k} g{g} tau{tau} delta{d}'] = lik.expected(LL, I, J, s, float(tau), 12., d)[0]
    return o
if __name__ == '__main__':
    inp, n = sys.argv[1], int(sys.argv[2]); a = sys.argv[3:]; ev.log(f'start {inp} {a}'); lik.report(ev.run(inp, ev.CMRG, rules, n, loo='loo' in a, src=next((x for x in a if x != 'loo'), None)), 'x0.3 g0.75 highest')
