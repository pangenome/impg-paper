#!/usr/bin/env python3
"""Why the rule points repairs sample-regions (tune): does the present impg see a difference between its pair and the new pair (cosine), and what decides in the likelihood, the reads or the expected reads. Truth used only to look.
Usage: why4.py INPUT PROCESSES"""
import sys, collections, numpy as np, ev, lik
def rules(R):
    C, T, O = ev.base(R); old = ev.pick(C, 1e-10, ev.order(R, O, T)); S = np.arange(len(R.samples)); I, J = R.I, R.J; A, L, _ = lik.final(R); new = lik.expected(A - L, I, J, lik.near(R), 1., 12., .03)[0]; top = lik.expected(A, I, J, lik.near(R), 1., 12., .03)[0]
    d = R.good[S, new].astype(int) - R.good[S, old]; n = R.isnode; M = R.M.astype('i8'); out = []
    for s in np.flatnonzero(d):
        a, b = old[s], new[s]; D = np.abs(M[I[a]] + M[J[a]] - M[I[b]] - M[J[b]]); same = C[s, a] - C[s, b] < 1e-10; onlymask = not D[R.kept].any(); out.append((int(d[s] > 0), bool(same), onlymask, A[s, b] - A[s, a], L[s, a] - L[s, b], int((D * R.length * n * R.kept).sum()), int((D * R.length * n * ~R.kept).sum())))
    R.out = out; return {'old': old, 'new': new, 'reads only': top}
def one(a): R = ev.load(*a); o = rules(R); return a[1], R.out
if __name__ == '__main__':
    from concurrent.futures import ProcessPoolExecutor
    inp, n = sys.argv[1], int(sys.argv[2]); P = ev.harness.part('cmrg-1X'); V = collections.defaultdict(list)
    with ProcessPoolExecutor(n) as ex:
        for t, o in ex.map(one, [(inp, t, r) for t in ev.CMRG for r in P if P[r] == 'tune'], chunksize=1): V[t] += o
    print('test', 'sample-regions', 'number', 'same cosine for both pairs', 'pairs differ only in masked features', 'reads alone prefer the new pair', 'expected reads alone prefer it', 'only the reads', 'only the expected reads', 'median ln L of the reads', 'median ln L of the expected reads', 'median bases that differ, used nodes', 'median bases that differ, masked nodes', sep='\t')
    for t in ev.CMRG:
        for k, name in ((1, 'repaired'), (0, 'spoiled')):
            x = [v for v in V[t] if v[0] == k]; a = np.array([[v[3], v[4], v[5], v[6]] for v in x]); print(ev.LAB[t], name, len(x), sum(v[1] for v in x), sum(v[2] for v in x), int((a[:, 0] > 1e-9).sum()), int((a[:, 1] > 1e-9).sum()), int(((a[:, 0] > 1e-9) & (a[:, 1] <= 1e-9)).sum()), int(((a[:, 0] <= 1e-9) & (a[:, 1] > 1e-9)).sum()), *(f'{y:.2f}' for y in np.median(a, 0)), sep='\t')
