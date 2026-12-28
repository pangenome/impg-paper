#!/usr/bin/env python3
"""Second round of node2.py around its best values: nodes and edges as observations, only from the counts that impg has today (coverage per node and edge). Usage: node3.py INPUT PROCESSES [loo]"""
import sys, itertools, numpy as np, ev, lik, node
def tables(R, phi, out):   # people x pairs for used nodes, used edges, masked nodes, masked edges
    n = R.isnode; k = R.kept; rd = lik.RD[R.inp]; lam = np.maximum(lik.rho(R) * rd, 1e-3); L = np.where(n, R.length if R.inp != 'syng' else 1, 0).astype(float); M = R.M.astype('i8'); one = ~n & k & (R.M.min(0) == 1) & (R.M.max(0) == 1); le = R.X[:, one].mean(1) / 2 if one.any() else lam; le = np.where(le > 0, le, lam); P = []
    for sel, l in ((n & k, lam), (~n & k, le), (n & ~k, lam), (~n & ~k, le)):
        if not sel.any(): P.append(0.); continue
        m, t = node.classes(M[:, sel], node.table(R.X[:, sel], L[sel], l, np.maximum(L[sel] / rd, 1), phi, .03, out, np.ones(sel.sum()))); P.append(node.pairsum(m, R.I, R.J, t).T)
    return P
def rules(R, loo=False):
    C, T, O = ev.base(R); tie = ev.order(R, O, T); bad = lik.out(R, loo); s = lik.near(R); o = {'impg': ev.pick(np.where(bad, -1, C), 1e-10, tie)}
    for phi, out in ((.05, .01), (.1, .01), (.1, .03), (.2, .01), (.2, .03), (.4, .01)):
        a, b, c, d = tables(R, phi, out)
        for we, wm in itertools.product((1, 2, 3), (0, .03, .1, .2)):
            LL = a + we * b + wm * (c + we * d)
            if np.ndim(LL) == 0: LL = C.copy()
            n = f'NB {phi} outlier {out} edges x{we} masked x{wm}'; X = np.where(bad, -1e9, LL); o[f'{n} highest'] = ev.pick(X, 1e-9, tie)
            if we < 3 and wm: o[f'{n} expected tau 4'] = lik.expected(X, R.I, R.J, s, 4., 12., .03)[0]; o[f'{n} cosine + 0.003 x'] = ev.pick(np.where(bad, -1e9, C + 3e-3 * LL), 1e-10, tie); o[f'{n} cosine + 0.01 x'] = ev.pick(np.where(bad, -1e9, C + 1e-2 * LL), 1e-10, tie)
    return o
if __name__ == '__main__': inp, n = sys.argv[1], int(sys.argv[2]); ev.log(f'start {sys.argv[1:]}'); lik.report(ev.run(inp, ev.CMRG, rules, n, loo='loo' in sys.argv), 'impg')
