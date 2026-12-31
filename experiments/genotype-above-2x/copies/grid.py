#!/usr/bin/env python3
"""Corrections of the rule on read pairs against called haplotypes that are too long, on every person and region of a test. It imports rule/scripts/final/rule.py and changes only the length terms.
Usage: grid.py INPUT TEST PROCESSES OUT.npz   INPUT = impgd (FastGA graphs) or impgw (wfmash graphs)
A setting = kappa (weight of the expected read pairs), extra (more weight for the expected read pairs of a group above the smallest or the median number that a candidate with the group has, so for a second copy),
  total (what the length that the reads give, 2 x bases / depth, says about the length of the pair: relative error sigma, shape gauss, student or long = only against pairs that are too long).
Out: right and bad [setting, region], settings, regions, n, and length = region, person, length by the reads, true length"""
import itertools, os, sys, tempfile, time
from concurrent.futures import ProcessPoolExecutor
inp, test, n, out = sys.argv[1:]; os.environ['FIT_COSTS'] = '2 4 0.4 4'
G = '/moosefs/guarracino/impg-paper/genotype-above-2x'; sys.path[:0] = [f'{G}/rule/scripts/final', f'{G}/scripts']
import numpy as np, rule as r, harness as h
r.HERE = f'{G}/cv'   # fit.cpp with the costs of FIT_COSTS
KAPPA = (.5, .75, 1.); EXTRA = [('none', 0.)] + [(u, x) for u in ('min', 'median') for x in (.25, .5, .75, 1.)]; TOTAL = [('none', 0.)] + [(s, v) for s in ('gauss', 'student', 'long') for v in (.05, .1, .2, .3)]
SET = list(itertools.product(KAPPA, EXTRA, TOTAL))
def one(region):
    T = h.truth(test); full = lambda B: B + np.triu(B, 1).T
    with tempfile.TemporaryDirectory(prefix='above2x.copies.', dir='/dev/shm') as tmp: s = r.Input(inp, test, region, tmp)
    m = h.mat(h.SET[test], region); R = np.zeros((2, len(SET)), 'i4'); N = 0; Z = []
    P = np.where(s.E > 0, s.E, np.nan); P[-1] = np.nan; X = {'none': np.zeros_like(s.E)}   # the last row holds what no virtual pair covers
    for u, f in (('min', np.nanmin), ('median', np.nanmedian)): X[u] = np.zeros_like(s.E); ok = ~np.isnan(P).all(1); X[u][ok] = np.maximum(s.E[ok] - f(P[ok], 1)[:, None], 0)
    pair = s.L[:, None] + s.L
    for p in s.people:
        if (p, region) not in T: continue
        N += 2; t = [m.t[x] for x in T[p, region]]; true = sum(b - a for _, a, b in map(h.split, T[p, region])); i = s.at.get(p); cos = s.cosine(p); s.cosine = lambda p, v=cos: v; seen = {}; lam = 0; L = 0.
        if i is not None:
            idx, cnt = s.idx[s.ptr[i]:s.ptr[i + 1]], s.cnt[s.ptr[i]:s.ptr[i + 1]].astype(float); x = s.X[s.people.index(p)]; bases = (x[s.node] * s.len[s.node]).sum(); core = s.core.any(); depth = (x[s.core] * s.len[s.core]).sum() / s.len[s.core].sum() if core else bases / s.L.mean(); lam = depth / 2 * cnt.sum() / bases if bases else 0.
            if core and lam: L = 2 * bases / depth
        Z.append((region, p, L, true))
        if lam:
            row = s.row[idx]; key, g = np.unique(np.concatenate([s.hash(row), s.key]), return_inverse=True); g = g.ravel(); a, b = g[:len(row)], g[len(row):]; f = 1 / (1 + r.PHI * np.bincount(a, cnt, len(key))); A = r.sums(row, cnt, f[a], r.LN); E = lam * (f[b] @ s.E); more = {u: lam * (f[b] @ X[u]) for u in X}; z = (pair - L) / L if L else np.zeros_like(pair)
            D = {(q, v): np.zeros_like(z) if q == 'none' else -(z / v) ** 2 / 2 if q == 'gauss' else -2.5 * np.log1p((z / v) ** 2 / 4) if q == 'student' else -(np.maximum(z, 0) / v) ** 2 / 2 for q, v in TOTAL}   # student: 4 degrees of freedom
        for k, (ka, (u, x), d) in enumerate(SET):
            if lam: e = ka * E + x * more[u]; S = full(np.triu(A - e[:, None] - e)) + D[d]
            q = r.call(s, S if lam else None, p)[:2]
            if q not in seen: c, v = m.ix(q[0]), m.ix(q[1]); assert c is not None and v is not None, (region, q); w = m.pair(c, v, *t); seen[q] = sum(y > 33 for y in w), sum(y <= 17 for y in w)
            R[:, k] += seen[q]
        del s.cosine
    return region, N, R, Z
if __name__ == '__main__':
    t0 = time.time(); reg = sorted(h.regions(test), key=lambda x: int(x.split('_')[1]) - int(x.split('_')[2])); r.log(f'start {inp} {test}: {len(reg)} regions, {len(SET)} settings, {n} processes'); O = []
    with ProcessPoolExecutor(int(n)) as ex:
        for k, o in enumerate(ex.map(one, reg)):
            O.append(o)
            if k % 25 == 0: r.log(f'{k + 1} regions')
    np.savez_compressed(out, right=np.stack([o[2][0] for o in O], 1), bad=np.stack([o[2][1] for o in O], 1), settings=np.array([(ka, u, x, q, v) for ka, (u, x), (q, v) in SET]), regions=np.array([o[0] for o in O]), n=np.array([o[1] for o in O]), length=np.array([z for o in O for z in o[3]]))
    r.log(f'end {inp} {test}: {sum(o[1] for o in O)} haplotypes, {time.time() - t0:.0f} s; first setting right {sum(o[2][0][0] for o in O)} very wrong {sum(o[2][1][0] for o in O)}')
