#!/usr/bin/env python3
"""Expected reads with a smaller share on the stretches that GRCh38 lacks (absent.py): the length of a candidate = sum of its bases x share(length of the stretch without GRCh38).
Usage: leff.py INPUT PROCESSES [loo]"""
import sys, numpy as np, ev, lik, absent
LB = absent.LB[:-1]   # 1 10 50 100 200 300 500 1000 2000 5000
def classes(R):   # candidates x (bases on GRCh38, bases in stretches of every class)
    g = np.load(f'{ev.D}/cache/gfa/{R.inp}/{R.region}.npz'); node = g['node']; at = np.full(node.max() + 1, -1); at[node] = np.arange(len(node)); L = R.length[R.isnode].astype('i8'); O = np.zeros((len(R.names), len(LB) + 1))
    for h in range(len(R.names)):
        ix = at[np.abs(g['walk'][g['ptr'][h]:g['ptr'][h + 1]])]; run, _ = absent.stretches(ix, L, g['ref']); np.add.at(O[h], np.where(run > 0, np.searchsorted(LB, run, side='right'), 0), L[ix])
    return O
MEAS = np.array([1, .89, .8, .75, .63, .46, .36, .29, .3, .3, .3])
def step(b, u): return np.concatenate([[1.], np.where(LB >= b, u, 1.)])
TAB = {'all 1': np.ones(11), 'measured': MEAS, 'measured from 100 on': np.where(np.arange(11) >= 4, MEAS, 1), **{f'{u} from {b} on': step(b, u) for b in (100, 200, 300, 500, 1000) for u in (.5, .3, .1)}}
def rules(R, loo=False):
    U, *fr = lik.frags(R); S = len(R.samples); I, J = R.I, R.J; bad = lik.out(R, loo); s = lik.near(R); A = lik.loglik(lik.groups(U, fr, S), I, J, *lik.eps(1, R.inp)); rho = lik.rho(R)[:, None]; C = classes(R); long = C[:, 6:].sum(1); o = {}; assert (C.sum(1) == (R.M[:, R.isnode].astype('i8') * R.length[R.isnode]).sum(1)).all()
    for n, t in TAB.items():
        l = C @ t; LL = A - .75 * rho * (l[I] + l[J]) / 2; LL[bad] = -1e9; o[n] = lik.expected(LL, I, J, s, 1., 12., .03)[0]
    R.long = int(np.ptp(long)); return o
def one(a): fn, inp, t, r, loo = a; R = ev.load(inp, t, r); o = rules(R, loo); return R.long, (t, r, R.samples, {k: (v, R.good[np.arange(len(v)), v], R.I[v], R.J[v]) for k, v in o.items()})
if __name__ == '__main__':
    from concurrent.futures import ProcessPoolExecutor
    inp, n, loo = sys.argv[1], int(sys.argv[2]), 'loo' in sys.argv; P = ev.harness.part('cmrg-1X'); ev.log(f'start {sys.argv[1:]}')
    with ProcessPoolExecutor(n) as ex: v = list(ex.map(one, [(None, inp, t, r, loo) for t in ev.CMRG for r in P if P[r] == 'tune'], chunksize=1))
    print('all regions'); lik.report([x for _, x in v], 'all 1'); k = [x for l, x in v if l >= 300]; print(f'\nregions where the candidates differ by 300 bases or more in stretches of 300 bases or more without GRCh38: {len({x[1] for x in k})}'); lik.report(k, 'all 1')
