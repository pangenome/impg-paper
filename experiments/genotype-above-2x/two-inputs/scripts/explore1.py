# First look at the ways to join two scores, tune regions only
import sys, itertools, collections, time
from concurrent.futures import ProcessPoolExecutor
from ev import *
D = {r: d for r, d in load([r for r in REG if PART[r] == 'tune']).items()}
eps = 1e-12
def lo(c): return np.where(np.isnan(c), np.nanmin(c, 1, keepdims=True), c)   # no SYNG candidate: the lowest score of the person
def L(c): return -np.log(np.maximum(1 - c * c, 1e-9))
def Z(c): return (c - c.mean(1, keepdims=True)) / np.maximum(c.std(1, keepdims=True), eps)
def rk(c): return -np.argsort(np.argsort(-c, 1), 1).astype(float)
def gate(c, s, d): return np.where(c.max(1, keepdims=True) - c <= d, s, -9.)   # s decides among the pairs within d of the best of c
def V(k):
    kind, inp, lam = k
    def fn(d, t):
        C = [lo(cosines(d, i, t)) for i in inp]
        if kind == 'one': return C[0]
        c, s = C[0], C[1]
        if kind == 'sum': return c + lam * s
        if kind == 'prod': return c * np.maximum(s, 1e-9) ** lam
        if kind == 'z': return Z(c) + lam * Z(s)
        if kind == 'log': return L(c) + lam * L(s)
        if kind == 'rank': return rk(c) + lam * rk(s)
        if kind == 'gate': return gate(c, s, lam)
        if kind == 'gateL': return gate(L(c), s, lam)
        if kind == 'sum3': return c + lam[0] * C[1] + lam[1] * C[2]
        if kind == 'log3': return L(c) + lam[0] * L(C[1]) + lam[1] * L(C[2])
    return fn
def run1(k): o = tally(D, V(k)); return k, [o[t, 'tune'] for t in TESTS]
two = [('impgd', 'syng'), ('impgw', 'syng'), ('impgd', 'impgw')]; lam = [.03, .1, .2, .3, .5, .7, 1, 1.5, 2, 3, 5, 10]
J = [('one', (i,), 0) for i in INP] + [(k, i, l) for k in ('sum', 'prod', 'z', 'log', 'rank') for i in two for l in lam]
J += [(k, i, l) for k in ('gate',) for i in [('impgd', 'syng'), ('impgw', 'syng'), ('syng', 'impgd'), ('syng', 'impgw')] for l in [1e-10, 1e-6, 1e-5, 1e-4, 3e-4, 1e-3, 2e-3, 5e-3, .01, .02, .05]] + [('gateL', i, l) for i in [('impgd', 'syng'), ('impgw', 'syng'), ('syng', 'impgd'), ('syng', 'impgw')] for l in [.001, .01, .02, .05, .1, .2, .3, .5]]
J += [(k, ('impgd', 'impgw', 'syng'), l) for k in ('sum3', 'log3') for l in itertools.product((.5, 1, 2), (.5, 1, 2, 3))]
log(f'{len(D)} tune regions, {sum(d["use"].sum() for d in D.values())} person-regions, {len(J)} variants'); print('kind', 'inputs', 'weight', *TESTS, 'sum', sep='\t', flush=True)
with ProcessPoolExecutor(int(sys.argv[1])) as ex:
    for k, o in ex.map(run1, J): print(k[0], '+'.join(k[1]), k[2], *o, sum(o), sep='\t', flush=True)
log('end')
