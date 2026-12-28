#!/usr/bin/env python3
"""Where the reads of a candidate can come from: every start of a read of 150 bases on every candidate, by how many of its bases lie on nodes of GRCh38 (the recruitment looks at alignments on GRCh38) and by the GC content of the 400 bases around its middle.
Out: cache/tlen/INPUT/REGION.npz: H = candidates x 16 (bases on GRCh38: 0, 1-10, 11-20, ... 141-150) x 21 (GC in steps of 5%), number of starts, end = bases before the first and after the last core node
Usage: tlen.py INPUT PROCESSES"""
import os, sys, numpy as np, ev, reads
from concurrent.futures import ProcessPoolExecutor
def one(a):
    inp, r = a; f = f'{reads.OLD}/{inp}/{r}/g.gfa'; z = np.load(f'{ev.D}/cache/gfa/{inp}/{r}.npz'); q = np.load(f'{ev.G}/feat/{inp}/cmrg-hprc/{r}.npz'); M = q['M'][:, q['isnode']]; core = {int(n) for n in z['node'][(M.min(0) == 1) & (M.max(0) == 1)]}
    ref = {int(n) for n in z['node'][z['ref'] > 0]}; sq = {int(c[1]): np.isin(np.frombuffer(c[2].strip().upper().encode(), 'u1'), [67, 71]) for c in (l.split('\t') for l in open(f) if l[0] == 'S')}; K = len(z['names']); H = np.zeros((K, 16, 21), 'i4'); E = np.zeros((K, 2), 'i4')
    for h in range(K):
        p = z['walk'][z['ptr'][h]:z['ptr'][h + 1]]; g = np.concatenate([sq[abs(x)][::1 if x > 0 else -1] for x in p]); ln = np.array([len(sq[abs(x)]) for x in p]); on = np.repeat([abs(x) in ref for x in p], ln); L = len(g); c = np.concatenate([[0], np.cumsum(g)]); o = np.concatenate([[0], np.cumsum(on)]); s = np.arange(max(L - 149, 0)); m = s + 75; lo, hi = np.maximum(m - 200, 0), np.minimum(m + 201, L)
        k = o[s + 150] - o[s]; b = np.where(k == 0, 0, (k + 9) // 10); np.add.at(H[h], (b, ((c[hi] - c[lo]) * 20 // (hi - lo))), 1); isc = np.flatnonzero([abs(x) in core for x in p]); cum = np.concatenate([[0], np.cumsum(ln)])
        if len(isc): E[h] = cum[isc[0]], L - cum[isc[-1] + 1]
    o = f'{ev.D}/cache/tlen/{inp}'; os.makedirs(o, exist_ok=True); np.savez_compressed(f'{o}/{r}.npz', names=z['names'], H=H, end=E); return int(H.sum()), int(H[:, 0].sum()), int(np.ptp(E, 0).max())
if __name__ == '__main__':
    inp, n = sys.argv[1], int(sys.argv[2]); ev.log(f'start {inp}')
    with ProcessPoolExecutor(n) as ex: v = list(ex.map(one, [(inp, r) for r in ev.harness.regions('cmrg-hprc')], chunksize=1))
    ev.log(f'end: {len(v)} regions, {sum(x[0] for x in v)} starts, {sum(x[1] for x in v)} without a base on GRCh38, largest spread of the bases outside of the core nodes: percentiles 50 90 99 100 {np.percentile([x[2] for x in v], [50, 90, 99, 100])}')
