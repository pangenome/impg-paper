#!/usr/bin/env python3
"""Limit on what one window of the region can say: the likelihood of a pair is the sum over windows of max(ln L of the window - best ln L of the window, -C). A window full of reads from another place of the genome, or with half the depth, cannot decide alone.
Windows of W bases cut at nodes that every candidate has once (blocks.py), a fragment belongs to the window of the node under the middle of its first mate.
Usage: rob.py INPUT PROCESSES [loo]"""
import sys, itertools, numpy as np, ev, lik
CS = (3, 6, 12, 25, 50, 100, 1e9)
def rules(R, loo=False, WS=(150, 500, 1500, 5000)):
    U, *fr = lik.frags(R); S = len(R.samples); I, J = R.I, R.J; rho = lik.rho(R)[:, None]; s = lik.near(R); bad = lik.out(R, loo); o = {}; e = lik.eps(1, R.inp); at = {int(n): i for i, n in enumerate(np.load(f'{ev.D}/cache/gfa/{R.inp}/{R.region}.npz')['node'])}; B = np.load(f'{ev.D}/cache/blocks/{R.inp}/{R.region}.npz'); nd = np.array([at[int(x)] for x in fr[5]]) if len(fr) > 5 else None
    q, a1, a2, e1, e2 = fr[:5]
    for W in WS:
        w = B[f'N_{W}'][nd]; b = B[f'B_{W}']; T = {c: np.zeros((S, len(I))) for c in CS}
        for k in range(b.shape[1]):
            m = w == k; LL = -.75 * rho * (b[I, k] + b[J, k]) / 2
            if m.any(): LL = LL + lik.loglik(lik.groups(U, (q[m], a1[m], a2[m], e1[m], e2[m]), S), I, J, *e)
            LL[bad] = -1e9; LL -= LL.max(1, keepdims=True)
            for c in CS: T[c] += np.maximum(LL, -c)
        for c in CS: T[c][bad] = -1e9; o[f'W{W} C{c:g} highest'] = ev.pick(T[c], 1e-9); o[f'W{W} C{c:g} expected'] = lik.expected(T[c], I, J, s, 1., 12., .03)[0]
    return o
if __name__ == '__main__':
    inp, n = sys.argv[1], int(sys.argv[2]); ev.log(f'start {sys.argv[1:]}'); lik.report(ev.run(inp, ev.CMRG, rules, n, loo='loo' in sys.argv), 'W5000 C1e+09 expected')
