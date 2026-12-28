#!/usr/bin/env python3
"""Likelihood of the depth on nodes and edges without the reads themselves (only the pack and the edges): used features weight 1, masked features a smaller weight, call = highest or most expected right haplotypes (tau large because neighbouring features share reads).
Usage: node2.py INPUT PROCESSES"""
import sys, itertools, numpy as np, ev, pp, post, node
def rules(R):
    C, T, O = ev.base(R); tie = ev.order(R, O, T); o = {'impg': ev.pick(C, 1e-10, tie)}; n = R.isnode; k = R.kept; lam, _ = pp.depth(R); lam = np.maximum(lam, 1e-3); rd = 88. if R.inp == 'syng' else 150.; L = np.where(n, R.length if R.inp != 'syng' else 1, 0).astype(float); M = R.M.astype('i8'); sim = post.near(R)
    ed = ~n; le = (R.X[:, ed & k & (R.M.min(0) == 1) & (R.M.max(0) == 1)]).mean(1) / 2 if (ed & k & (R.M.min(0) == 1) & (R.M.max(0) == 1)).any() else lam * .97; le = np.where(le > 0, le, lam)   # depth of the edges, a read must cross them
    for phi, out in ((.05, 0), (.05, .01), (.02, .01), (.1, .01)):
        P = {}
        for name, sel, l in (('nodes used', n & k, lam), ('edges used', ed & k, le), ('nodes masked', n & ~k, lam), ('edges masked', ed & ~k, le)):
            if not sel.any(): P[name] = 0.; continue
            m, t = node.classes(M[:, sel], node.table(R.X[:, sel], L[sel], l, np.maximum(L[sel] / rd, 1), phi, .03, out, np.ones(sel.sum()))); P[name] = node.pairsum(m, R.I, R.J, t).T
        for we, wm in itertools.product((0, .5, 1), (0, .03, .1, .3, 1)):
            LL = P['nodes used'] + we * P['edges used'] + wm * (P['nodes masked'] + we * P['edges masked'])
            if np.ndim(LL) == 0: LL = C.copy()
            o[f'NB {phi} outlier {out} edges x{we} masked x{wm} highest'] = ev.pick(LL, 1e-9, tie)
            if out and phi == .05:
                for tau in (3, 6, 12): o[f'NB {phi} outlier {out} edges x{we} masked x{wm} expected, tau {tau}'] = post.expected(LL, R.I, R.J, sim, float(tau), 12.)
                for b in (1e-4, 1e-3): o[f'NB {phi} outlier {out} edges x{we} masked x{wm} cosine + {b:g} x'] = ev.pick(C + b * LL, 1e-10, tie)
    return o
if __name__ == '__main__':
    inp, n = sys.argv[1], int(sys.argv[2]); ev.log(f'start {inp}'); res = ev.run(inp, ev.CMRG, rules, n); c, N = ev.table(res); print('rule', *(ev.LAB[t] for t in ev.CMRG), 'sum', 'repaired/spoiled/changed at 1X 2X 5X 30X', sep='\t')
    for k in c: d = ev.compare(res, 'impg', k); print(k, *(c[k][t] for t in ev.CMRG), sum(c[k].values()), *('/'.join(map(str, d[t])) for t in ev.CMRG), sep='\t')
    ev.log(f'end, haplotypes {dict(N)}')
