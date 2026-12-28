#!/usr/bin/env python3
"""Complexity of every node of a region graph = the smallest share of different 16-mers in a window of 100 bases that touches the node, over all candidates (the measure of the mask of impg, before its threshold and its merging of windows).
Usage: complexity.py PROCESSES INPUT PART...   Out: data/complexity/INPUT/REGION.npy (one number per node, in the order of feat/, 1 = no 16-mer twice in any window)"""
import os, sys, time, numpy as np
from concurrent.futures import ProcessPoolExecutor
import ties as k
from reason import graph, GR, COMP, CODE, distinct
def job(a):
    inp, r = a; S, P = graph(f"{GR['cmrg-hprc']}/{inp}/{r}/g.gfa"); z = np.load(f'{k.G}/feat/{inp}/cmrg-hprc/{r}.npz'); nodes = [int(x) for x in z['keys'][z['isnode']]]; at = {x: i for i, x in enumerate(nodes)}; m = np.ones(len(nodes))
    for w in P.values():
        s = np.concatenate([S[x] if x > 0 else COMP[S[-x]][::-1] for x in w])
        if len(s) <= 100: continue
        c = distinct(CODE[s].astype(np.int64), 16, 100) / 85; L = np.array([len(S[abs(x)]) for x in w]); e = np.cumsum(L); b = e - L; lo = np.minimum(np.maximum(b - 99, 0), len(c) - 1); hi = np.minimum(e, len(c)); hi = np.maximum(hi, lo + 1); v = np.minimum.reduceat(np.r_[c, 1.], np.stack([lo, hi], 1).ravel())[::2]; np.minimum.at(m, [at[abs(x)] for x in w], v)
    np.save(f'{k.O}/data/complexity/{inp}/{r}.npy', m.astype('f4')); return m, z['kept'][z['isnode']], np.load(f"{k.O}/data/reason/cmrg-hprc.{inp}/{r}.npz")['low']
if __name__ == '__main__':
    inp = sys.argv[2]; os.makedirs(f'{k.O}/data/complexity/{inp}', exist_ok=True); distinct(np.zeros(300, np.int64), 16, 100)
    for p in sys.argv[3:]:
        t0 = time.time()
        with ProcessPoolExecutor(int(sys.argv[1])) as ex: v = list(ex.map(job, [(inp, r) for r in k.part(p)]))
        m, kept, low = (np.concatenate([x[i] for x in v]) for i in range(3)); print(inp, p, 'regions', len(v), 'nodes', len(m), 'hidden by low complexity', int(low.sum()), 'a window under 1 touches them', int((low & (m < 1)).sum()), 'not hidden and under 1', int((~low & (m < 1)).sum()), 'share of the hidden nodes under', {t: round(float((m[low] < t).mean()), 3) for t in (.3, .5, .7, .8, .9, .95, .98, 1)}, 'seconds', round(time.time() - t0), flush=True)
