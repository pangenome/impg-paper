"""Fast evaluation: all pairs of the common candidates of a region for all people at once, from base/REGION.npz.
  D = load()                      {region: arrays}
  cosines(d, inp, test)           people x pairs, the cosine of impg (nan where SYNG has no candidate)
  pick(d, S)                      column of the best pair of every person, ties within 1e-10 by the names in the order of the graph (impg on a graph)
  tally({test: picks})            right haplotypes per part"""
import numpy as np, functools
from concurrent.futures import ThreadPoolExecutor
from common import *
PART = h.part('cmrg-hprc'); REG = h.regions('cmrg-hprc'); TESTS = list(DEP)
def load(regions=REG):
    def one(r):
        d = dict(np.load(f'{W}/base/{r}.npz')); n = len(d['names']); d['i'], d['j'] = np.triu_indices(n); d['r'] = r; d['use'] = d['H'][:, 0] != 255; d['part'] = PART[r]; u = d['syng_row']; d['u'] = np.where(u < 0, 0, u); d['none'] = (u[d['i']] < 0) | (u[d['j']] < 0); return r, d
    with ThreadPoolExecutor(16) as ex: return dict(ex.map(one, regions))
def parts(d, inp, t):   # a = sum w x g, b = sum w g g, s = sum w x x for every pair
    i, j = d['i'], d['j']; A = d[f'A.{inp}.{t}']; K = d[f'K.{inp}']; s = d[f'S.{inp}.{t}']
    if inp == 'syng': i, j = d['u'][i], d['u'][j]
    k = np.diag(K); return A[:, i] + A[:, j], k[i] + k[j] + 2 * K[i, j], s
def cosines(d, inp, t):
    a, b, s = parts(d, inp, t); q = np.sqrt(np.maximum(b, 0) * s[:, None]); c = np.divide(a, q, out=np.zeros_like(a), where=q > 0)
    if inp == 'syng' and d['none'].any(): c[:, d['none']] = np.nan
    return c
def pick(d, S, tie=TIE):
    S = np.where(np.isnan(S), -np.inf, S); top = S.max(1, keepdims=True); return np.where(top - S < tie, d['tie'], 1 << 60).argmin(1)
def right(d, p):   # 0, 1 or 2 right haplotypes of every person that the tables count
    return d['H'][np.arange(len(p)), p][d['use']]
def tally(D, fn, tests=TESTS):   # {(test, part): right haplotypes}
    o = {}
    for t in tests:
        for r, d in D.items(): k = t, d['part']; o[k] = o.get(k, 0) + int(right(d, pick(d, fn(d, t))).sum())
    return o
