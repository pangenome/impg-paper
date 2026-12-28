#!/usr/bin/env python3
"""Point likelihood with the reads expected from the starts that the recruitment can find: grid of the smallest number of bases on GRCh38 (m), the share of reads found without them (u), the weight of the expected reads (g) and GC. Usage: pp2.py INPUT PROCESSES"""
import sys, itertools, numpy as np, ev, pp
GC = np.array([.1, .4, .6, .75, .93, .93, .93, .93, .935, .945, .966, 1.01, 1.054, 1.15, 1.2, 1.2, 1.15, .94, .8, .7, .7]) / .95   # coverage against GC content, diag1 on the tune regions at 30X
def rules(R):
    C, T, O = ev.base(R); tie = ev.order(R, O, T); o = {'impg': ev.pick(C, 1e-10, tie)}; U, s, z = pp.reads(R); lam, n = pp.depth(R); I, J = R.I, R.J; H = np.load(f'{ev.D}/cache/tlen/{R.inp}/{R.region}.npz')['H'].astype(float); N = np.zeros((len(R.samples), len(U))); np.add.at(N, (s, z['a']), 1)
    LL = N @ np.log(U[:, I].astype(float) + U[:, J] + .01)
    o['length'] = ev.pick(LL - .75 * lam[:, None] * (R.len[I] + R.len[J]) / 150, 1e-9, tie)
    for m, u, gc, g in itertools.product((2, 3, 4, 5, 7), (0, .1, .25, .5), (0, 1), (.75, 1)):
        w = GC if gc else np.ones(21); t = (H[:, m:].sum(1) + u * H[:, :m].sum(1)) @ w; o[f'm{10 * m - 9} u{u} gc{gc} g{g}'] = ev.pick(LL - g * lam[:, None] * (t[I] + t[J]) / 150, 1e-9, tie)
    return o
if __name__ == '__main__':
    inp, n = sys.argv[1], int(sys.argv[2]); ev.log(f'start {inp}'); res = ev.run(inp, ev.CMRG, rules, n); c, N = ev.table(res); print('rule', *(ev.LAB[t] for t in ev.CMRG), 'sum', 'repaired/spoiled/changed at 1X 2X 5X 30X', sep='\t')
    for k in c: d = ev.compare(res, 'impg', k); print(k, *(c[k][t] for t in ev.CMRG), sum(c[k].values()), *('/'.join(map(str, d[t])) for t in ev.CMRG), sep='\t')
    ev.log(f'end, haplotypes {dict(N)}')
