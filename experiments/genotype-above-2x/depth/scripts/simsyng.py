#!/usr/bin/env python3
"""The same as simcal.py for the SYNG index: how many syncmers that two candidates do not share make one edit. Usage: simsyng.py PROCESSES"""
import sys, numpy as np, ev, simcal
from concurrent.futures import ProcessPoolExecutor
def one(r):
    R = ev.load('syng', 'cmrg-hprc', r); n = R.isnode; o = []
    for sel in (n, n & R.kept): d = simcal.dist(R.M[:, sel].astype('i8'), np.ones(sel.sum())); o.append(d)
    T = np.array(sorted({x for t in R.truth for x in t})); C = np.array([R.q[:, x].argmax() for x in T]); q = R.q[:, T]; k = np.arange(len(R.names))[:, None] != C[None]; ln = np.minimum(R.len[:, None], R.len[None])[:, C]; return q[k], [(d[:, C][k], d.T[:, C][k]) for d in o], ln[k], (R.M[:, n].sum(1) / R.len).mean()
if __name__ == '__main__':
    P = ev.harness.part('cmrg-hprc')
    with ProcessPoolExecutor(int(sys.argv[1])) as ex: v = list(ex.map(one, [r for r in P if P[r] == 'tune']))
    q = np.concatenate([x[0] for x in v]); L = np.concatenate([x[2] for x in v]); hi = q > 33; print('pairs', len(q), 'with QV over 33', int(hi.sum()), 'syncmers per base', np.mean([x[3] for x in v]))
    for k, name in enumerate(('all syncmers', 'used syncmers')):
        A, B = (np.concatenate([x[1][k][j] for x in v]) for j in (0, 1))
        for en, E in (('max', np.maximum(A, B)), ('mean', (A + B) / 2)):
            for f in (1/15, 1/10, 1/8, 1/7, 1/6, 1/5, 1/4, 1/3, 1/2, .7, 1, 1.5): p = E * f / L < 1 / 2000; print(name, en, f'1/{1 / f:.2g}', 'same answer', round(float((p == hi).mean()), 4), 'called near and is', round(float(hi[p].mean()), 4), 'is near and called', round(float(p[hi].mean()), 4), sep='\t')
