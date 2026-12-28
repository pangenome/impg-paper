"""Observed against expected read pairs of the true pair, by class of place: held once by all candidates (core), held by all in other numbers of copies (repeat), held by some (partial). Tune regions only.
rate.py INPUT TEST TAG PROCESSES REGION... ; without regions: every tune region, one line each"""
import os, sys
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'NUMBA_NUM_THREADS'): os.environ[v] = '1'
import numpy as np, units as u; h = u.h
from concurrent.futures import ProcessPoolExecutor
def one(a):
    inp, t, tag, r = a; g = u.Reg(inp, t, r, tag); at = {}; [at.setdefault(x, i) for i, x in enumerate(g.ix)]; tr_, tp, ti, tn = g.tile; B = lambda row: np.where((u.BIN[row[:, :-1]] == 1).all(1), np.where((u.LEV[row[:, :-1]] == u.LEV[row[:, :1]]).all(1), 0, 1), 2); kt, kr = B(tr_), B(g.row); O = []
    for s, tr in g.true.items():
        if any(x not in g.mat.p or g.mat.p[x] not in at for x in tr): continue
        o = g.person(s, (), caps=()); i, j = (at[g.mat.p[x]] for x in tr); a = g.at[s]; q = slice(g.ptr[a], g.ptr[a + 1]); n = np.bincount(kr[g.idx[q]], g.cnt[q], 3); e = sum(np.bincount(kt[ti[tp[x]:tp[x + 1]]], tn[tp[x]:tp[x + 1]], 3) for x in (i, j)) * o['lam']; O.append((*n, *e))
    O = np.array(O); return r, len(O), g.L, O
if __name__ == '__main__':
    inp, t, tag, n = sys.argv[1:5]; R = sys.argv[5:] or [r for r, q in h.part('cmrg-hprc').items() if q == 'tune']; assert all(h.part('cmrg-hprc')[r] == 'tune' for r in R)
    print('region people length core_observed/expected repeat_observed/expected repeat_expected_share partial_observed/expected partial_expected_share')
    with ProcessPoolExecutor(int(n)) as ex: V = list(ex.map(one, [(inp, t, tag, r) for r in R]))
    x = lambda O, k: O[:, k].sum() / max(O[:, 3 + k].sum(), 1e-9)
    for r, k, L, O in sorted(V, key=lambda v: x(v[3], 1) if v[3][:, 4].sum() > .02 * v[3][:, 3:].sum() else 9): print(r, k, int(np.median(L)), *(f'{x(O, q):.2f}' if q == 0 else f'{x(O, q):.2f} {O[:, 3 + q].sum() / O[:, 3:].sum():.3f}' for q in range(3)))
