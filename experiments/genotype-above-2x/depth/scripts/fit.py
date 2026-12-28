#!/usr/bin/env python3
"""Share of the fragments that the true pair holds (both mates on one of the two sequences, one mate, none), by the edits of the best place, tune regions. With loo: the nearest pair without the two sequences of the person. Truth used only to look. Usage: fit.py INPUT TEST PROCESSES [loo]"""
import sys, numpy as np, ev, pp, mix
from concurrent.futures import ProcessPoolExecutor
inp, t = sys.argv[1:3]; loo = 'loo' in sys.argv; EB = np.array([0, 1, 2, 3, 5, 8, 12, 20, 10**9])
def one(r):
    R = ev.load(inp, t, r); U, s, z = pp.reads(R); q, a1, a2, e1, e2 = mix.frags(R, U, s, z); mx = np.maximum(e1, e2); b = np.searchsorted(EB, mx, side='right') - 1; o = np.zeros((len(EB), 5)); who = np.array([x.split('#')[0] for x in R.names]); T = np.array([[np.where((who == n) & loo, -1, R.q[:, x]).argmax() for x in p] for n, p in zip(R.samples, R.truth)]); two = a2 >= 0; B = np.where(two, a2, a1); f = np.zeros((len(q), 2), int)
    for h in (0, 1): c = T[q, h]; f[:, h] = (U[a1, c] > 0).astype(int) + (U[B, c] > 0)
    m = f.max(1); lo = U[a1].min(1) if len(a1) else a1; info = ~((U[a1] > 0).all(1) & (U[B] > 0).all(1))
    for k, v in ((0, m == 2), (1, m == 1), (2, m == 0)): np.add.at(o[:, k], b[v], 1)
    np.add.at(o[:, 3], b[info], 1); np.add.at(o[:, 4], b[info & (m < 2)], 1); return r, o
if __name__ == '__main__':
    P = ev.harness.part(t)
    with ProcessPoolExecutor(int(sys.argv[3])) as ex: v = list(ex.map(one, [r for r in P if P[r] == 'tune']))
    O = sum(o for _, o in v); print('edits', 'fragments', 'both mates fit', 'one mate', 'none', 'fragments that tell candidates apart', 'of these not on the true pair', sep='\t')
    for i, x in enumerate(O): print(EB[i], int(x[:3].sum()), *(f'{y / max(x[:3].sum(), 1):.4f}' for y in x[:3]), int(x[3]), f'{x[4] / max(x[3], 1):.4f}', sep='\t')
    x = O.sum(0); print('all', int(x[:3].sum()), *(f'{y / x[:3].sum():.4f}' for y in x[:3]), int(x[3]), f'{x[4] / x[3]:.4f}', sep='\t'); w = sorted(((o[:, 4].sum() / max(o[:, 3].sum(), 1), r, int(o[:, 3].sum())) for r, o in v), reverse=True); print('regions with the largest share of telling fragments off the true pair', *(f'{r} {x:.3f} of {n}' for x, r, n in w[:15]), sep='\n'); print('median region', np.median([x[0] for x in w]))
