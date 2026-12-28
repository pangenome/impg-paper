#!/usr/bin/env python3
"""The sums of the cosine in blocks of features, so that every union of blocks has its cosine: nk and ek = nodes and edges that impg uses, nm and em = nodes and edges that the mask of the input leaves out. Weight ln(H/n) and weight 1.
Usage: base2.py PROCESSES   Out: base2/REGION.npz   A.INPUT.BLOCK.TEST, S.INPUT.BLOCK.TEST, K.INPUT.BLOCK (and A1, S1, K1 with weight 1)"""
import os, sys
os.environ['OMP_NUM_THREADS'] = os.environ['OPENBLAS_NUM_THREADS'] = '1'
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from common import *
def one(r):
    o = {}
    for i in INP:
        for t in DEP:
            z = np.load(f'{G}/feat/{i}/{t}/{r}.npz'); M = z['M'].astype(float); X = z['X'].astype(float); n = (M > 0).sum(0); w = np.where(n > 0, np.log(len(M) / np.maximum(n, 1)), 0); k = z['kept']; s = z['isnode']
            for b, q in dict(nk=k & s, ek=k & ~s, nm=~k & s, em=~k & ~s).items():
                m, x, v = M[:, q], X[:, q], w[q]
                o[f'A.{i}.{b}.{t}'] = (v * x) @ m.T; o[f'S.{i}.{b}.{t}'] = (v * x * x).sum(1); o[f'A1.{i}.{b}.{t}'] = x @ m.T; o[f'S1.{i}.{b}.{t}'] = (x * x).sum(1)
                if t == 'cmrg-hprc': o[f'K.{i}.{b}'] = (m * v) @ m.T; o[f'K1.{i}.{b}'] = m @ m.T; o[f'n.{i}.{b}'] = np.array([q.sum(), (v > 0).sum()])
    np.savez(f'{W}/base2/{r}.npz', **o); return r
if __name__ == '__main__':
    os.makedirs(f'{W}/base2', exist_ok=True); R = h.regions('cmrg-hprc'); log(f'start: {len(R)} regions')
    with ProcessPoolExecutor(int(sys.argv[1])) as ex: log(f'end: {len(list(ex.map(one, sorted(R, key=lambda r: int(r.split("_")[1]) - int(r.split("_")[2])))))} regions')
