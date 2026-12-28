#!/usr/bin/env python3
"""Expected reads of one copy for every person: from the features that every candidate holds exactly once (two copies in every pair, weight 0 in the cosine), for nodes and for edges.
Usage: base3.py PROCESSES   Out: base3/REGION.npz   D.INPUT.BLOCK.TEST = people x (mean, median, mean without the lowest and highest tenth) / 2, c.INPUT.BLOCK = number of such features"""
import os, sys
os.environ['OMP_NUM_THREADS'] = os.environ['OPENBLAS_NUM_THREADS'] = '1'
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from common import *
def one(r):
    o = {}
    for i in INP:
        for t in DEP:
            z = np.load(f'{G}/feat/{i}/{t}/{r}.npz'); M, X, k, s = z['M'], z['X'].astype(float), z['kept'], z['isnode']; core = k & (M.min(0) == 1) & (M.max(0) == 1)
            for b, q in dict(nk=core & s, ek=core & ~s).items():
                x = np.sort(X[:, q], 1); n = x.shape[1]; c = n // 10; o[f'c.{i}.{b}'] = np.array(n)
                o[f'D.{i}.{b}.{t}'] = np.stack([x.mean(1), np.median(x, 1), x[:, c:n - c].mean(1)], 1) / 2 if n else np.full((len(X), 3), np.nan)
    np.savez(f'{W}/base3/{r}.npz', **o); return r, {k: int(v) for k, v in o.items() if k[0] == 'c'}
if __name__ == '__main__':
    os.makedirs(f'{W}/base3', exist_ok=True); R = h.regions('cmrg-hprc'); log(f'start: {len(R)} regions')
    with ProcessPoolExecutor(int(sys.argv[1])) as ex: o = list(ex.map(one, R))
    for k in o[0][1]: v = np.array([x[1][k] for x in o]); log(f'{k}: features on every candidate once, median {np.median(v)}, regions with under 20: {(v < 20).sum()}, with 0: {(v == 0).sum()}')
