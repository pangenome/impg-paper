#!/usr/bin/env python3
"""Reads as points with a local depth factor: the reads of a window share a random factor (Gamma, mean 1, variance phi), so the expected reads of the pair cost (reads + 1/phi) ln(1 + phi x expected) per window in place of the expected reads. phi = 0 is the Poisson.
Usage: nbin.py INPUT PROCESSES [loo]"""
import sys, itertools, numpy as np, ev, pp, pp3, post, blocks
def reads(R):   # as pp.reads, with the window of every read
    z = np.load(f'{ev.D}/cache/reads/{R.inp}/{R.test}/{R.region}.npz'); S = [str(s) for s in np.load(f'{ev.G}/feat/{R.inp}/{R.test}/{R.region}.npz')['samples']]; at = np.full(256, -1); at[[S.index(s) for s in R.samples]] = np.arange(len(R.samples)); s = at[z['s']]; k = s >= 0; return z['U'], s[k], {c: z[c][k] for c in ('frag', 'mate', 'a', 'b', 'e', 'al', 'node', 'off')}
def cost(R, s, z, lam, phi, W, b):   # people x pairs: cost of the expected fragments
    nid = np.array([int(k) for k in R.keys[R.isnode]]); ix = np.searchsorted(nid, z['node']); w = b[f'N_{W}'][ix]; B = b[f'B_{W}'].astype(float); K = np.zeros((len(R.samples), B.shape[1])); np.add.at(K, (s, w), .5); var = np.ptp(B, 0) > 0; o = np.zeros((len(R.samples), len(R.I)))
    for q in np.flatnonzero(var):
        T = B[R.I, q] + B[R.J, q]; u, inv = np.unique(T, return_inverse=True); mu = lam[:, None] / 300 * u[None]; o += ((K[:, q:q + 1] + 1 / phi) * np.log1p(phi * mu))[:, inv] if phi else mu[:, inv]
    return o
def rules(R, loo=False):
    U, s, z = reads(R); lam, n = pp.depth(R); I, J = R.I, R.J; L2 = (R.len[I] + R.len[J]) / 300.; a1, a2, F = pp3.group(U, s, z, len(R.samples)); b = np.load(f'{ev.D}/cache/blocks/{R.inp}/{R.region}.npz'); o = {}; B = pp3.frag_ll(U, a1, a2, F, I, J, .01)
    if loo: who = np.array([x.split('#')[0] for x in R.names]); B[np.array([(who[I] == p) | (who[J] == p) for p in R.samples])] = -1e9
    o['length .75'] = ev.pick(B - .75 * lam[:, None] * L2, 1e-9); o['length 1'] = ev.pick(B - lam[:, None] * L2, 1e-9)
    for W, phi in itertools.product(blocks.WS, (0, .003, .01, .03, .1, .3, 1)):
        c = cost(R, s, z, lam, phi, W, b)
        for g in (.75, 1): o[f'W{W} phi{phi} g{g}'] = ev.pick(B - g * c, 1e-9)
    return o
if __name__ == '__main__':
    inp, n = sys.argv[1], int(sys.argv[2]); ev.log(f'start {inp}'); res = ev.run(inp, ev.CMRG, rules, n, loo=len(sys.argv) > 3); c, N = ev.table(res); print('rule', *(ev.LAB[t] for t in ev.CMRG), 'sum', 'repaired/spoiled/changed against length .75 at 1X 2X 5X 30X', sep='\t')
    for k in c: d = ev.compare(res, 'length .75', k); print(k, *(c[k][t] for t in ev.CMRG), sum(c[k].values()), *('/'.join(map(str, d[t])) for t in ev.CMRG), sep='\t')
    ev.log(f'end, haplotypes {dict(N)}')
