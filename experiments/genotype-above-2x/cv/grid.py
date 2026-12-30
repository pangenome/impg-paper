#!/usr/bin/env python3
"""Right (QV over 33) and very wrong (QV up to 17) haplotypes of the rule on read pairs for every combination of its constants, per region, FastGA graphs. It imports rule/scripts/final/rule.py and changes only its constants.
Usage: grid.py TEST PROCESSES MISMATCH OPEN BASE BROKEN OUT.npz     HERE/fit = fit.cpp with the four costs read from FIT_COSTS
Out: right[setting, region], bad[setting, region], settings (eta, alpha, kappa, phi, close), regions, haplotypes per region"""
import itertools, math, os, sys, tempfile, time
from concurrent.futures import ProcessPoolExecutor
test, n, *costs, out = sys.argv[1:]; os.environ['FIT_COSTS'] = ' '.join(costs)
G = '/moosefs/guarracino/impg-paper/genotype-above-2x'; sys.path[:0] = [f'{G}/rule/scripts/final', f'{G}/scripts']
import numpy as np, rule as r, harness as h
r.HERE = os.path.dirname(os.path.abspath(__file__))
ETA, ALPHA, KAPPA, PHI, CLOSE = (.003, .01, .03), (0, .15, .3), (.25, .5, .75, 1), (0, .1, .2, .4), (300, 1000, 3000)
SET = list(itertools.product(ETA, ALPHA, PHI, KAPPA, CLOSE))
LN = {(e, a): np.stack([np.log(e * math.exp(a * c) + r.VAL[:, None] + r.VAL[None, :]) for c in range(26)]).astype('f4') for e in ETA for a in ALPHA}
def one(region):
    T = h.truth(test)
    with tempfile.TemporaryDirectory(prefix='above2x.cv.', dir='/dev/shm') as tmp: s = r.Input('impgd', test, region, tmp)
    share = -np.log(s.near) / r.CLOSE; near = {c: np.exp(-c * share) for c in CLOSE}; m = h.mat(h.SET[test], region); R = np.zeros((2, len(SET)), 'i4'); N = 0
    for p in s.people:
        if (p, region) not in T: continue
        N += 2; t = [m.t[x] for x in T[p, region]]; i = s.at.get(p); cos = s.cosine(p); s.cosine = lambda p, v=cos: v; seen = {}; lam = 0
        if i is not None:
            idx, cnt = s.idx[s.ptr[i]:s.ptr[i + 1]], s.cnt[s.ptr[i]:s.ptr[i + 1]].astype(float); x = s.X[s.people.index(p)]; bases = (x[s.node] * s.len[s.node]).sum(); depth = (x[s.core] * s.len[s.core]).sum() / s.len[s.core].sum() if s.core.any() else bases / s.L.mean(); lam = depth / 2 * cnt.sum() / bases if bases else 0.
        if lam: row = s.row[idx]; key, g = np.unique(np.concatenate([s.hash(row), s.key]), return_inverse=True); g = g.ravel(); a, b = g[:len(row)], g[len(row):]; size = np.bincount(a, cnt, len(key))
        k = 0
        for e, al, ph in itertools.product(ETA, ALPHA, PHI):
            if lam: f = 1 / (1 + ph * size); A = r.sums(row, cnt, f[a], LN[e, al]); E = lam * (f[b] @ s.E)
            for ka in KAPPA:
                if lam: B = np.triu(A - ka * E[:, None] - ka * E); S = B + np.triu(B, 1).T
                for c in CLOSE:
                    s.near = near[c]; q = r.call(s, S if lam else None, p)[:2]
                    if q not in seen: u, v = m.ix(q[0]), m.ix(q[1]); assert u is not None and v is not None, (region, q); w = m.pair(u, v, *t); seen[q] = sum(z > 33 for z in w), sum(z <= 17 for z in w)
                    R[:, k] += seen[q]; k += 1
        del s.cosine
    return region, N, R
if __name__ == '__main__':
    t0 = time.time(); reg = sorted(h.regions(test), key=lambda x: int(x.split('_')[1]) - int(x.split('_')[2])); r.log(f'start {test} costs {costs}: {len(reg)} regions, {len(SET)} settings, {n} processes'); O = []
    with ProcessPoolExecutor(int(n)) as ex:
        for k, o in enumerate(ex.map(one, reg)):
            O.append(o)
            if k % 25 == 0: r.log(f'{k + 1} regions')
    np.savez_compressed(out, right=np.stack([o[2][0] for o in O], 1), bad=np.stack([o[2][1] for o in O], 1), settings=np.array([(e, a, k, p, c) for e, a, p, k, c in SET]), regions=np.array([o[0] for o in O]), n=np.array([o[1] for o in O]))
    r.log(f'end {test} costs {costs}: {sum(o[1] for o in O)} haplotypes, {time.time() - t0:.0f} s')
