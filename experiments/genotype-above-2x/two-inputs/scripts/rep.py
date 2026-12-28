#!/usr/bin/env python3
"""Share of repeated sequence around every feature: of the nodes within 300 bases on the walk of every candidate that holds the feature, how many some candidate holds more than once (on a graph by bases), mean over the places.
Usage: rep.py PROCESSES   Out: rep/REGION.npz, INPUT = one value per feature"""
import os, sys
os.environ['OMP_NUM_THREADS'] = os.environ['OPENBLAS_NUM_THREADS'] = '1'
import re
from concurrent.futures import ProcessPoolExecutor
from local import walks, edge
from like import *
def one(r):
    out = {}
    for i in INP:
        z = np.load(f'{G}/feat/{i}/cmrg-hprc/{r}.npz'); M = z['M']; keys = [str(k) for k in z['keys']]; s = z['isnode']; ln = z['length'].astype(float); many = M.max(0) > 1; node = {int(k): a for a, k in enumerate(keys) if s[a]}; ed = {}; tot = np.zeros(len(keys)); occ = np.zeros(len(keys)); B = 300
        for a, k in enumerate(keys):
            if not s[a]: ed[tuple(map(int, k.split(','))) if i == 'syng' else edge(*(int(b[1:]) * (1 if b[0] == '>' else -1) for b in re.findall('[<>][0-9]+', k)))] = a
        for v, p in walks(i, r, [str(x) for x in z['names']]):
            f = np.array([node[abs(int(x))] for x in v]); mid = p + ln[f] / 2; wt = ln[f] if i != 'syng' else np.ones(len(f)); c1, c2 = np.concatenate([[0], np.cumsum(wt)]), np.concatenate([[0], np.cumsum(wt * many[f])]); g = np.array([ed[edge(int(a), int(b))] for a, b in zip(v, v[1:])], int)
            for a, m in ((f, mid), (g, (mid[:-1] + mid[1:]) / 2)):
                lo, hi = np.searchsorted(mid, m - B), np.searchsorted(mid, m + B, 'right'); n = c1[hi] - c1[lo]; np.add.at(tot, a, np.divide(c2[hi] - c2[lo], n, out=many[a].astype(float), where=n > 0)); np.add.at(occ, a, 1)
        out[i] = tot / np.maximum(occ, 1)
    np.savez(f'{W}/rep/{r}.npz', **out); q = np.load(f'{G}/feat/syng/cmrg-hprc/{r}.npz'); v = q['kept'] & (q['M'].min(0) != q['M'].max(0)); return r, float((out['syng'][v] > .5).mean()) if v.any() else 0, int(v.sum())
if __name__ == '__main__':
    os.makedirs(f'{W}/rep', exist_ok=True); log('start')
    with ProcessPoolExecutor(int(sys.argv[1])) as ex: o = list(ex.map(one, sorted(REG, key=lambda r: int(r.split('_')[1]) - int(r.split('_')[2]))))
    v = np.array([x[1] for x in o]); log(f'end: share of the SYNG features that differ and lie in repeats, over the regions: median {np.median(v):.2f}, 75% {np.quantile(v, .75):.2f}, regions with over half {(v > .5).sum()}, all features {np.average(v, weights=[x[2] for x in o]):.2f}'); print([(r, round(a, 2), n) for r, a, n in o if r in ('chr8_143204801_143220980', 'chr1_155184370_155194793', 'chr18_77249848_77278080', 'chr17_78991716_79010392')])
