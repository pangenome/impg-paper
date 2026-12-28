#!/usr/bin/env python3
"""Can the graph say which panel sequences are nearly equal (QV over 33)? Bases of the nodes that two candidates do not share, against the edit distance, tune regions. Usage: simcal.py INPUT PROCESSES"""
import sys, numpy as np, numba as nb, ev
from concurrent.futures import ProcessPoolExecutor
@nb.njit(cache=True)
def dist(M, L):   # bases only in i, bases only in j
    K = len(M); o = np.zeros((K, K))
    for i in range(K):
        for j in range(K):
            t = 0.
            for n in range(M.shape[1]):
                if M[i, n] > M[j, n]: t += L[n] * (M[i, n] - M[j, n])
            o[i, j] = t
    return o
def one(a):
    inp, r = a; R = ev.load(inp, 'cmrg-hprc', r); n = R.isnode; d = dist(R.M[:, n].astype('i8'), R.length[n].astype(float)); z = np.load(f'{ev.G}/qv/cmrg-hprc/{r}.npz'); m = ev.harness.mat('cmrg-hprc', r); ix = [m.ix(x) for x in R.names]; tr = sorted({x for t in R.truth for x in t}); at = {}
    for x in tr: at[x] = R.q[:, x].argmax()
    T = np.array(tr); C = np.array([at[x] for x in tr]); q = R.q[:, T]; A = d[:, C]; B = d.T[:, C]; ln = R.len[C][None]; own = np.arange(len(R.names))[:, None] == C[None]; k = ~own; return r, q[k], A[k], B[k], np.broadcast_to(ln, q.shape)[k]
if __name__ == '__main__':
    inp = sys.argv[1]; P = ev.harness.part('cmrg-hprc')
    with ProcessPoolExecutor(int(sys.argv[2])) as ex: v = list(ex.map(one, [(inp, r) for r in P if P[r] == 'tune']))
    q, A, B, L = (np.concatenate([x[i] for x in v]) for i in range(1, 5)); hi = q > 33; print('pairs of sequences', len(q), 'with QV over 33', int(hi.sum()))
    for name, E in (('sum', A + B), ('max', np.maximum(A, B)), ('mean', (A + B) / 2)):
        for f in (.25, .4, .5, .6, .7, .8, 1, 1.2, 1.5):
            p = np.maximum(E * f, .5) / L < 10 ** -3.3; print(name, f, 'same answer', round(float((p == hi).mean()), 4), 'called near and is', round(float(hi[p].mean()), 4), 'is near and called', round(float(p[hi].mean()), 4), sep='\t')
