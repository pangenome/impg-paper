#!/usr/bin/env python3
"""Windows of the region that every candidate has: cut at nodes that all candidates visit once (core nodes, order of the first candidate that is GRCh38), a new window starts when the shared part of GRCh38 and the other nodes since the last cut have W bases or more on the median candidate.
Out: cache/blocks/INPUT/REGION.npz: for each W the bases of every candidate in every window (B_W: candidates x windows) and the window of every node (N_W, by the node order of the feature file)
Usage: blocks.py INPUT PROCESSES"""
import os, sys, numpy as np, ev
from concurrent.futures import ProcessPoolExecutor
WS = (150, 500, 1500, 5000, 10**9)
def one(a):
    inp, r = a; z = np.load(f'{ev.D}/cache/gfa/{inp}/{r}.npz'); q = np.load(f'{ev.G}/feat/{inp}/cmrg-hprc/{r}.npz'); nd = q['isnode']; M = q['M'][:, nd]; L = q['length'][nd].astype('i8'); node = z['node']; at = {int(n): i for i, n in enumerate(node)}; core = (M.min(0) == 1) & (M.max(0) == 1); K = len(z['names'])
    walk = [np.array([at[abs(int(x))] for x in z['walk'][z['ptr'][h]:z['ptr'][h + 1]]]) for h in range(K)]; ref = [i for i, n in enumerate(z['names']) if str(n).lower().startswith('grch38')][0]; order = [n for n in walk[ref] if core[n]]; rank = np.full(len(L), -1); rank[order] = np.arange(len(order)); nc = len(order); seg = np.zeros((K, nc + 1), 'i8'); votes = {}
    for h in range(K):   # bases after every core node, the piece before the first one is 0
        s = np.maximum.accumulate(np.where(rank[walk[h]] >= 0, np.arange(len(walk[h])), -1)); g = np.where(s >= 0, rank[walk[h]][np.maximum(s, 0)] + 1, 0); np.add.at(seg[h], g, L[walk[h]])
        for n, b in zip(walk[h], g): votes.setdefault((int(n), int(b)), 0); votes[int(n), int(b)] += 1
    best = {}; [best.__setitem__(n, (v, b)) for (n, b), v in votes.items() if v > best.get(n, (0, 0))[0]]; home = np.array([best[n][1] for n in range(len(L))]); med = np.median(seg, 0); out = {}
    for W in WS:
        w = np.zeros(nc + 1, int); c = 0; k = 0
        for b in range(nc + 1):
            w[b] = k; c += med[b]
            if c >= W: k += 1; c = 0
        w = np.minimum(w, max(k - (c < W / 2 and k > 0), 0)); B = np.zeros((K, w.max() + 1), 'i8'); np.add.at(B.T, w, seg.T); out[f'B_{W}'] = B.astype('i4'); out[f'N_{W}'] = w[home].astype('i4')
    o = f'{ev.D}/cache/blocks/{inp}'; os.makedirs(o, exist_ok=True); np.savez_compressed(f'{o}/{r}.npz', names=z['names'], **out); return nc, [out[f'B_{W}'].shape[1] for W in WS], all((out[f'B_{W}'].sum(1) == (M * L).sum(1)).all() for W in WS)
if __name__ == '__main__':
    inp, n = sys.argv[1], int(sys.argv[2]); ev.log(f'start {inp}')
    with ProcessPoolExecutor(n) as ex: v = list(ex.map(one, [(inp, r) for r in ev.harness.regions('cmrg-hprc')], chunksize=1))
    ev.log(f'end: {len(v)} regions, core nodes median {np.median([x[0] for x in v])}, smallest {min(x[0] for x in v)}, windows for W {WS}: {np.median([x[1] for x in v], 0)}, bases agree in {sum(x[2] for x in v)}')
