#!/usr/bin/env python3
"""Depth of one haplotype from the region, from all regions of the person, or between the two (the depth of the person counts as 1 / cv^2 fragments). Usage: pdepth.py INPUT PROCESSES [loo]"""
import sys, numpy as np, ev, lik
from concurrent.futures import ProcessPoolExecutor
def depth(a): inp, t, r = a; R = ev.load(inp, t, r); c = R.isnode & R.kept & (R.M.min(0) == 1) & (R.M.max(0) == 1); return t, R.samples, lik.rho(R), int(R.length[c].sum())
def rules(R, loo, P):
    U, *fr = lik.frags(R); S = len(R.samples); I, J = R.I, R.J; bad = lik.out(R, loo); s = lik.near(R); A = lik.loglik(lik.groups(U, fr, S), I, J, *lik.eps(1, R.inp)); lost = np.load(f'{ev.D}/cache/kmer/{R.inp}/{R.region}.npz')['lost'].astype(float); l = R.len - .9 * lost; L2 = (l[I] + l[J]) / 2; c = R.isnode & R.kept & (R.M.min(0) == 1) & (R.M.max(0) == 1); Lc = R.length[c].sum(); rr = lik.rho(R); rp = np.array([P[R.test][x] for x in R.samples]); o = {}
    for g in (.75, .85, 1):
        for n, rho in [('region', rr), ('person', rp), *((f'region and person, cv {cv}', (1 / cv ** 2 + rr * Lc) / (1 / cv ** 2 / rp + Lc)) for cv in (.05, .1, .2, .4))]:
            LL = A - g * rho[:, None] * L2; LL[bad] = -1e9; o[f'g{g} {n}'] = lik.expected(LL, I, J, s, 1., 12., .03)[0]
    return o
if __name__ == '__main__':
    inp, n = sys.argv[1], int(sys.argv[2]); ev.log(f'start {sys.argv[1:]}'); part = ev.harness.part('cmrg-1X'); D = {t: {} for t in ev.CMRG}; V = {t: [] for t in ev.CMRG}
    with ProcessPoolExecutor(n) as ex:
        for t, S, rho, L in ex.map(depth, [(inp, t, r) for t in ev.CMRG for r in part if part[r] == 'tune'], chunksize=2):
            for x, y in zip(S, rho): D[t].setdefault(x, []).append(y)
            V[t].append((L, rho))
    P = {t: {s: float(np.median(v)) for s, v in D[t].items()} for t in D}; [ev.log(f'{ev.LAB[t]}: depth of one haplotype of a person, bases per base: median {np.median(list(P[t].values())) * 150:.2f}, smallest {min(P[t].values()) * 150:.2f}, largest {max(P[t].values()) * 150:.2f}') for t in P]; ev.log(f'core bases of a region, percentiles 0 5 50: {np.percentile([x[0] for x in V["cmrg-1X"]], [0, 5, 50])}')
    lik.report(ev.run(inp, ev.CMRG, rules, n, loo='loo' in sys.argv, P=P), 'g0.75 region')
