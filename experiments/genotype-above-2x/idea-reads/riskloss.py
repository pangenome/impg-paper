"""Tune regions at 30X where the pair with the highest score is right and the choice by expected right haplotypes is not: what the likely pairs look like."""
import os, sys
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'NUMBA_NUM_THREADS'): os.environ[v] = '1'
import numpy as np, units as u
from concurrent.futures import ProcessPoolExecutor
h = u.h; E = 1e-3
def region(r):
    T = {E: u.table(E)}; g = u.Reg('impgd', 'cmrg-hprc', r, 'base'); res = []
    for s in g.true:
        o = g.person(s, (E,), tables=T); f = o['ll'][E] - o['lam'] * o['L']; a = g.first(o, f); k = u.risk(f, (o['share'] < 1 / 2000).astype(float)); b = g.first(o, k)
        if g.hi[s][a] != g.hi[s][b]:
            m = g.mat; q = m.q; t = [m.t[x] for x in g.true[s]]; res.append((r, s, int(g.hi[s][a]), int(g.hi[s][b]), round(f[a] - f[b], 2), round(k[a], 4), round(k[b], 4), int((f > f[a] - 7).sum() // 2), a, b, [round(float(q[g.ix[x], y]), 1) for x in (*a, *b) for y in t], [int(g.far[a[0], x]) for x in b], [int(g.far[a[1], x]) for x in b], [int(g.L[x]) for x in (*a, *b)]))
    return res
if __name__ == '__main__':
    R = [r for r, q in h.part('cmrg-hprc').items() if q == 'tune']; u.pairs(np.zeros((1, 3), 'u1'), np.zeros(1, 'i4'), np.ones(1, 'i4'), *u.table(.1))
    with ProcessPoolExecutor(48) as ex: V = [x for v in ex.map(region, R) for x in v]
    print(len(V)); print(*sorted(V, key=lambda x: x[2] - x[3]), sep='\n')
