#!/usr/bin/env python3
"""Per region: common candidates, quality of every pair, and for each input and test the sums of the cosine (A = sum w x M per person and candidate, S = sum w x x, K = sum w M M per pair of candidates).
Usage: base.py PROCESSES   Out: base/REGION.npz"""
import os, sys
os.environ['OMP_NUM_THREADS'] = os.environ['OPENBLAS_NUM_THREADS'] = '1'
import numpy as np, collections
from concurrent.futures import ProcessPoolExecutor
from common import *
T = h.truth('cmrg-hprc')
def one(r):
    o = {}; C = collections.Counter(); g = None
    for t in DEP:
        for i in INP:
            f = feat(i, t, r)
            if g is None: g = f; people = f.samples; o['names'] = np.array(f.names); o['people'] = np.array(people); o['tie'] = tie_rank(f.names, f.order)
            assert f.samples == people and (i == 'syng' or f.names == g.names), (r, t, i)
            if i == 'syng':
                u = unify(g.names, f.names); o['syng_row'] = u; o['syng_names'] = np.array(f.names); C['syng_outside'] = len(set(range(len(f.names))) - set(u)); C['graph_only'] = int((u < 0).sum())
            w = np.where((f.X * f.w).any(1)[:, None], f.w, 1.)   # weight 1 when no read lies on a feature with weight, as impg
            C[f'{t} {i} weight 1'] += int((~(f.X * f.w).any(1)).sum())
            o[f'A.{i}.{t}'] = (w * f.X) @ f.M.T; o[f'S.{i}.{t}'] = (w * f.X * f.X).sum(1)
            if t == 'cmrg-hprc': o[f'K.{i}'] = (f.M * f.w) @ f.M.T; o[f'K1.{i}'] = f.M @ f.M.T; o[f'one.{i}'] = np.array([f.M.shape[1], (f.w > 0).sum(), f.w.sum(), (f.M.min(0) != f.M.max(0)).sum(), f.length[f.w > 0].sum()], float)
            o[f'one.{i}.{t}'] = ~(f.X * f.w).any(1); k = (f.M.min(0) == 1) & (f.M.max(0) == 1) & f.isnode; o[f'depth.{i}.{t}'] = np.array([np.median(x[k]) / 2 if k.sum() >= 20 else np.nan for x in f.X])
    m = h.mat('cmrg-hprc', r); n = len(g.names); H = np.full((len(people), n * (n + 1) // 2), 255, np.uint8); Q = np.zeros(H.shape, np.float32)
    for p, s in enumerate(people):
        if (s, r) in T: H[p], Q[p] = high(m, g.names, T[s, r])
    o['H'], o['Q'] = H, Q; np.savez(f'{W}/base/{r}.npz', **o); return r, n, C
if __name__ == '__main__':
    os.makedirs(f'{W}/base', exist_ok=True); R = h.regions('cmrg-hprc'); log(f'start: {len(R)} regions, tests {list(DEP)}, inputs {INP}'); C = collections.Counter(); n = 0
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        for r, k, c in ex.map(one, sorted(R, key=lambda r: int(r.split('_')[1]) - int(r.split('_')[2]))): C += c; n += k
    log(f'end: {n} common candidates, {dict(C)}')
