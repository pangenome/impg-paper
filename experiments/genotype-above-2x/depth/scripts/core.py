#!/usr/bin/env python3
"""Regions without a used node that every candidate has once: bases of the nodes that at least a share of the candidates has once. No truth. Usage: core.py PROCESSES"""
import sys, os, numpy as np, ev
from concurrent.futures import ProcessPoolExecutor
def one(a):
    inp, r = a; z = np.load(f'{ev.G}/feat/{inp}/cmrg-hprc/{r}.npz'); M = z['M']; n = z['isnode']; L = z['length'].astype(float) if inp != 'syng' else np.ones(len(n)); s = (M == 1).mean(0); return inp, r, len(M), [int(L[n & z['kept'] & (s >= t)].sum()) for t in (1, .95, .9, .8, .5)], int(L[n & (s >= 1)].sum()), int(L[n].sum())
if __name__ == '__main__':
    with ProcessPoolExecutor(int(sys.argv[1])) as ex: v = list(ex.map(one, [(i, r) for i in ('impgd', 'impgw', 'syng') for r in ev.harness.regions('cmrg-hprc')]))
    P = ev.harness.part('cmrg-hprc'); print('input', 'region', 'part', 'candidates', 'bases (syncmers) of used nodes that 100% 95% 90% 80% 50% of the candidates have once', '100% with the masked ones', 'all nodes', sep='\t')
    for i, r, k, x, m, a in v:
        if x[0] < 1000 * (i != 'syng') + 20 * (i == 'syng'): print(i, r, P[r], k, *x, m, a, sep='\t')
