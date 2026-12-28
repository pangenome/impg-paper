#!/usr/bin/env python3
"""The likelihood of the fragments added to the cosine of impg with one weight: ln L + c x cosine (c = 0: likelihood alone, large c: cosine alone). Usage: comb.py INPUT PROCESSES [loo] [SOURCE]"""
import sys, numpy as np, ev, lik
def rules(R, loo, src):
    C, T, O = ev.base(R); U, *fr = lik.frags(R, src); S = len(R.samples); I, J = R.I, R.J; bad = lik.out(R, loo); s = lik.near(R); G = lik.groups(U, fr, S); LL = lik.loglik(G, I, J, *lik.eps(1, R.inp)) - .75 * lik.rho(R)[:, None] * (R.len[I] + R.len[J]) / 2; o = {}
    c0 = np.where(bad, -1, C); o['impg'] = ev.pick(c0, 1e-10, ev.order(R, O, T))
    for c in (0, 10, 30, 100, 300, 1000, 3000, 10000, 100000): X = np.where(bad, -1e9, LL + c * C); o[f'c{c} highest'] = ev.pick(X, 1e-9); o[f'c{c} expected'] = lik.expected(X, I, J, s, 1., 12., .03)[0]
    return o
if __name__ == '__main__':
    inp, n = sys.argv[1], int(sys.argv[2]); a = sys.argv[3:]; ev.log(f'start {sys.argv[1:]}'); lik.report(ev.run(inp, ev.CMRG, rules, n, loo='loo' in a, src=next((x for x in a if x != 'loo'), None)), 'impg')
