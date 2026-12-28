#!/usr/bin/env python3
"""Likelihood of the SYNG reads (only syncmers that impg uses): size of the outlier part, expected reads by bases or by used syncmers, weight of the cosine. Usage: synggrid.py PROCESSES [loo] [pairs = without the reads that have no mate]"""
import sys, itertools, numpy as np, ev, lik
def rules(R, loo=False, src='syngk'):
    C, T, O = ev.base(R); U, *fr = lik.frags(R, src); S = len(R.samples); I, J = R.I, R.J; bad = lik.out(R, loo); s = lik.near(R); G = lik.groups(U, fr, S); n = R.isnode; M = R.M[:, n].astype('i8'); sp = np.median(R.len / np.maximum(M.sum(1), 1)); use = M[:, R.kept[n]].sum(1) * sp; rho = lik.rho(R)[:, None]; o = {'impg': ev.pick(np.where(bad, -1, C), 1e-10, ev.order(R, O, T))}
    for k in (1, .3, .1, .03):
        A = lik.loglik(G, I, J, *lik.eps(k, 'syng'))
        for (ln, l), g, c in itertools.product((('bases', R.len), ('used syncmers', use)), (.25, .5, .75, 1), (0, 10, 30, 100)): o[f'x{k} {ln} g{g} cosine x{c}'] = lik.expected(np.where(bad, -1e9, A - g * rho * (l[I] + l[J]) / 2 + c * C), I, J, s, 1., 12., .03)[0]
        for c in (0, 30, 100): o[f'x{k} no length cosine x{c}'] = lik.expected(np.where(bad, -1e9, A + c * C), I, J, s, 1., 12., .03)[0]
    return o
if __name__ == '__main__': n = int(sys.argv[1]); ev.log(f'start {sys.argv[1:]}'); lik.report(ev.run('syng', ev.CMRG, rules, n, loo='loo' in sys.argv, src='syngk.pairs' if 'pairs' in sys.argv else 'syngk'), 'impg')
