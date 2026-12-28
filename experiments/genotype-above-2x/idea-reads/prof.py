"""Time of the parts of the score for one region: prof.py INPUT TEST REGION PEOPLE"""
import os, sys, time
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'NUMBA_NUM_THREADS'): os.environ[v] = '1'
import numpy as np, units as u
inp, t, r, n = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]); e = (1e-3, .25); T = {e: u.table(*e)}; P = [(1, 0, 0, 0), (1, 10, 0, 10), (1, 25, .02, 10)]
t0 = time.time(); g = u.Reg(inp, t, r); print('load', round(time.time() - t0, 2), 's, candidates', g.H, 'rows', len(g.row), 'tile rows', len(g.tile[0])); S = list(g.true)[:n]; g.person(S[0], (e,), tables=T, caps=[(e, P)])
for out in (False, True):
    for name, kw in (('ll', {}), ('ll + cap', {'caps': [(e, P)]})): t0 = time.time(); [g.person(s, (e,), tables=T, out=out, **kw) for s in S]; print('out' if out else 'in', name, round((time.time() - t0) / n * 1000, 1), 'ms per person')
o = g.person(S[0], (e,), tables=T, caps=[(e, P)]); d = o['cap'][(*e, 1, 0, 0, 0)] - (o['ll'][e] - o['lam'] * o['L']); print('no cap against ll - lam L: difference is a constant within', float(np.ptp(d)), 'nats')
