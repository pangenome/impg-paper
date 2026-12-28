#!/usr/bin/env python3
"""Where the likelihood is still wrong (tune regions): wrong haplotypes per region at every depth, beside the present impg, COSIGT and Locityper, and what decides against the best right pair (reads or length). Truth used only to look.
Usage: err.py INPUT PROCESSES"""
import sys, collections, numpy as np, ev, lik
def rules(R):
    S = len(R.samples); I, J = R.I, R.J; A, L, _ = lik.final(R); LL = A - L; o, E = lik.expected(LL, I, J, lik.near(R), 1., 12., .03); top = R.good.max(1); out = []
    for s in range(S):
        if R.good[s, o[s]] == 2: continue
        k = np.flatnonzero(R.good[s] == top[s]); b = k[LL[s, k].argmax()]; c = o[s]; out.append((R.samples[s], int(top[s]), int(R.good[s, c]), LL[s, c] - LL[s, b], A[s, c] - A[s, b], L[s, b] - L[s, c], R.len[I[c]] + R.len[J[c]] - R.len[I[b]] - R.len[J[b]], E[s]))
    R.out = out; return {'rule': o}
def one(a): inp, t, r = a; R = ev.load(inp, t, r); o = rules(R)['rule']; return t, r, len(R.samples), R.out
if __name__ == '__main__':
    from concurrent.futures import ProcessPoolExecutor
    inp, n = sys.argv[1], int(sys.argv[2]); P = ev.harness.part('cmrg-1X'); st = {t: ev.harness.stored(t) for t in ev.CMRG}; W = collections.defaultdict(dict); prog = {'impgd': 'fastga', 'impgw': 'wfmash', 'syng': 'syng'}[inp]; D = collections.defaultdict(list)
    with ProcessPoolExecutor(n) as ex:
        for t, r, S, out in ex.map(one, [(inp, t, r) for t in ev.CMRG for r in P if P[r] == 'tune'], chunksize=1): W[r][t] = sum(2 - x[2] for x in out); D[t] += [(r, *x) for x in out]
    bad = lambda t, r, p: sum(2 - (sum(x > 33 for x in v[2:]) if v else 0) for k, v in st[t][p].items() if k[1] == r)
    print('region', 'bases', *(f'{l} {ev.LAB[t]}' for l in ('rule', 'impg', 'cosigt', 'locityper') for t in ev.CMRG), sep='\t')
    for r in sorted(W, key=lambda r: -sum(W[r].values())): print(r, int(r.split('_')[2]) - int(r.split('_')[1]), *(W[r][t] for t in ev.CMRG), *(bad(t, r, p) for p in (prog, 'cosigt', 'locityper') for t in ev.CMRG), sep='\t')
    print(); print('test', 'region', 'sample', 'best possible', 'right', 'LL call - LL best right pair', 'of this the reads', 'of this the length', 'bases of the call - bases of the right pair', 'expected right', sep='\t')
    for t in ev.CMRG:
        for x in sorted(D[t]): print(ev.LAB[t], *(f'{y:.2f}' if isinstance(y, float) else y for y in x), sep='\t')
