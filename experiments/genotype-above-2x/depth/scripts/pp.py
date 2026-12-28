#!/usr/bin/env python3
"""First look at the likelihood of the reads as points on the pair: every read counts once, ln(copies of the read in the pair + eps), minus the reads expected on the bases of the pair.
Usage: pp.py INPUT PROCESSES"""
import sys, numpy as np, ev
def reads(R):
    z = np.load(f'{ev.D}/cache/reads/{R.inp}/{R.test}/{R.region}.npz'); S = [str(s) for s in np.load(f'{ev.G}/feat/{R.inp}/{R.test}/{R.region}.npz')['samples']]; at = np.full(256, -1); at[[S.index(s) for s in R.samples]] = np.arange(len(R.samples)); s = at[z['s']]; k = s >= 0; return z['U'], s[k], {c: z[c][k] for c in ('frag', 'mate', 'a', 'b', 'e', 'al')}
def depth(R):   # coverage of one haplotype: nodes that every candidate has once
    c = R.isnode & R.kept & (R.M.min(0) == 1) & (R.M.max(0) == 1); L = R.length[c].astype(float) if R.inp != 'syng' else np.ones(c.sum()); return (R.X[:, c] * L).sum(1) / max(L.sum(), 1) / 2, L.sum()
def rules(R):
    C, T, O = ev.base(R); tie = ev.order(R, O, T); o = {'impg': ev.pick(C, 1e-10, tie)}; U, s, z = reads(R); lam, n = depth(R); I, J = R.I, R.J; L2 = (R.len[I] + R.len[J]) / 150.
    for emax in (2, 5, 1000):
        N = np.zeros((len(R.samples), len(U))); k = z['e'] <= emax; np.add.at(N, (s[k], z['a'][k]), 1)
        for eps in (1e-1, 1e-2, 1e-3, 1e-5):
            LL = N @ np.log(U[:, I].astype(float) + U[:, J] + eps)
            for g in (0, .5, .75, 1, 1.25): o[f'pp e<={emax} eps{eps:g} g{g}'] = ev.pick(LL - g * lam[:, None] * L2, 1e-9, tie)
    return o
if __name__ == '__main__':
    inp, n = sys.argv[1], int(sys.argv[2]); ev.log(f'start {inp}'); res = ev.run(inp, ev.CMRG, rules, n); c, N = ev.table(res); print('rule', *(ev.LAB[t] for t in ev.CMRG), 'repaired/spoiled/changed at 1X 2X 5X 30X', sep='\t')
    for k in c: d = ev.compare(res, 'impg', k); print(k, *(c[k][t] for t in ev.CMRG), *('/'.join(map(str, d[t])) for t in ev.CMRG), sep='\t')
    ev.log(f'end, haplotypes {dict(N)}')
