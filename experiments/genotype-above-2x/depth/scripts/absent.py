#!/usr/bin/env python3
"""Reads on the sequence that GRCh38 lacks: reads seen / reads expected on the true pair (depth of one haplotype x copies), by the length of the stretch without a node of GRCh38 and by the distance of the read's middle from the end of the stretch. Tune regions. Truth used only to measure.
Usage: absent.py INPUT TEST PROCESSES"""
import sys, collections, numpy as np, ev, lik
from concurrent.futures import ProcessPoolExecutor
LB = np.array([1, 10, 50, 100, 200, 300, 500, 1000, 2000, 5000, 10**9]); DB = np.array([0, 25, 50, 75, 100, 150, 200, 300, 400, 500, 1000, 10**9])
def stretches(walk, L, ref):   # per step of the walk: bases of its stretch without GRCh38 (0 = on GRCh38), bases of the stretch before the step
    n = len(walk); on = ref[walk] > 0; run = np.zeros(n, 'i8'); bef = np.zeros(n, 'i8'); i = 0
    while i < n:
        if on[i]: i += 1; continue
        j = i; c = 0
        while j < n and not on[j]: bef[j] = c; c += L[walk[j]]; j += 1
        run[i:j] = c; i = j
    return run, bef
def one(a):
    inp, t, r = a; R = ev.load(inp, t, r); g = np.load(f'{ev.D}/cache/gfa/{inp}/{r}.npz'); node = g['node']; at = {int(n): i for i, n in enumerate(node)}; L = R.length[R.isnode].astype('i8'); M = R.M[:, R.isnode].astype('i8'); rho = lik.rho(R); z = np.load(f'{ev.D}/cache/reads/{inp}/{t}/{r}.npz'); S = [str(s) for s in np.load(f'{ev.G}/feat/{inp}/{t}/{r}.npz')['samples']]; pos = np.array([at[int(x)] for x in z['node']]); off = z['off'].astype('i8'); O = np.zeros((len(LB), len(DB), 2)); per = []
    W = {}
    for i, s in enumerate(R.samples):
        c = [int(R.q[:, x].argmax()) for x in R.truth[i]]; cop = M[c[0]] + M[c[1]]; k = z['s'] == S.index(s); cnt = np.bincount(pos[k], minlength=len(L)); done = set(); p, o = pos[k], off[k]; q = np.argsort(p, kind='stable'); p, o = p[q], o[q]; st = np.searchsorted(p, np.arange(len(L) + 1))
        for h in dict.fromkeys(c):
            if h not in W: w = g['walk'][g['ptr'][h]:g['ptr'][h + 1]]; ix = np.array([at[abs(int(x))] for x in w]); W[h] = (ix, w > 0, *stretches(ix, L, g['ref']))
            ix, fw, run, bef = W[h]; acc = collections.defaultdict(lambda: [0., 0.])
            for u in np.flatnonzero(run):
                n = ix[u]
                if n in done or cop[n] == 0: continue
                done.add(n); lb = np.searchsorted(LB, run[u], side='right') - 1; b = np.arange(L[n]); e = bef[u] + (b if fw[u] else L[n] - 1 - b); d = np.minimum(e, run[u] - 1 - e); db = np.searchsorted(DB, d, side='right') - 1; ex = np.bincount(db, minlength=len(DB)) * cop[n] * rho[i]; x = o[st[n]:st[n + 1]]; ob = np.bincount(db[np.clip(x, 0, L[n] - 1)], minlength=len(DB)) if len(x) else np.zeros(len(DB)); O[lb, :, 0] += ob; O[lb, :, 1] += ex
                if run[u] >= 500: acc[int(run[u]), int(u - 0)][0] += ob.sum(); acc[int(run[u]), int(u)][1] += ex.sum()
            by = collections.defaultdict(lambda: [0., 0.])
            for (rl, u), (x, y) in acc.items(): by[rl][0] += x; by[rl][1] += y
            per += [(r, rl, x, y) for rl, (x, y) in by.items()]
    return O, per
if __name__ == '__main__':
    inp, t = sys.argv[1:3]; P = ev.harness.part(t)
    with ProcessPoolExecutor(int(sys.argv[3])) as ex: v = list(ex.map(one, [(inp, t, r) for r in P if P[r] == 'tune'], chunksize=1))
    O = sum(x[0] for x in v); print('bases of the stretch', 'reads seen', 'expected', 'share', *(f'share at {d}+ bases from its end' for d in DB[:-1]), sep='\t')
    for i, l in enumerate(LB[:-1]): print(f'{l}+', *(round(x) for x in O[i].sum(0)), round(O[i, :, 0].sum() / max(O[i, :, 1].sum(), 1e-9), 3), *(f'{O[i, d, 0] / O[i, d, 1]:.3f} ({O[i, d, 1]:.0f})' if O[i, d, 1] > 0 else '-' for d in range(len(DB) - 1)), sep='\t')
    per = [x for y in v for x in y[1]]; b = np.array([x[2] / x[3] for x in per if x[3] > 5]); print('stretches of 500 bases or more with over 5 expected reads', len(b), 'regions', len({x[0] for x in per}), 'share, percentiles 5 25 50 75 95', np.round(np.percentile(b, [5, 25, 50, 75, 95]), 3)); c = collections.defaultdict(list); [c[x[0], x[1]].append(x[2] / x[3]) for x in per if x[3] > 5]; print(*(f'{r} {l} bases, {len(x)} haplotypes, median share {np.median(x):.2f}' for (r, l), x in sorted(c.items(), key=lambda y: -len(y[1]))[:60]), sep='\n')
