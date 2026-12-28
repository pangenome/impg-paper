"""Grids over sums of the parts of parts.py, tune regions, with the choice by expected right haplotypes. Ties: higher score, higher cosine, order of the candidates (the final script has the exact order of impg).
Usage: combo.py FOLDER MODE GRID PROCESSES OUT.tsv   MODE = both (candidates of the graph) or syng (candidates of the SYNG index), GRID = name of a function here, {rule: (function of G, S, C, n -> score, weight of the closeness)}
Out: rule, right haplotypes at 1X 2X 5X 30X, sum, the same without the sequences of the person"""
import os, pickle, sys, time
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'NUMBA_NUM_THREADS'): os.environ[v] = '1'
import numpy as np, glob; from concurrent.futures import ProcessPoolExecutor
import units as u
def choose(v, I, J, G, cos, tol=0.):   # row of the called pair: highest expected number of right haplotypes, then score, then cosine
    k = np.argsort(-v, kind='stable')[:400]; k = k[np.isfinite(v[k])]; p = np.exp(v[k] - v[k[0]]); m = p > 1e-4; k = k[m]; p = p[m] / p[m].sum(); e = np.round(u.expect(p, I[k], J[k], G), 6) if G is not None else p; w = np.flatnonzero(e >= e.max() - tol); w = w[v[k[w]] >= v[k[w]].max() - 1e-6]; return k[w[np.argmax(np.round(cos[k[w]], 9))]] if len(w) > 1 else k[w[0]]
def first():
    F = {'graph': lambda o: o['G'], 'syng groups': lambda o: o['S'], 'syng counts': lambda o: o['C']}
    for w in (.05, .1, .2, .3, .5, 1): F[f'graph + {w} syng groups'] = lambda o, w=w: o['G'] + w * o['S']
    for w in (.02, .05, .1, .2, .3, .5): F[f'graph + {w} counts'] = lambda o, w=w: o['G'] + w * o['C']
    for w in (.02, .05, .1, .2, .3, .5, 1): F[f'syng groups + {w} counts'] = lambda o, w=w: o['S'] + w * o['C']
    for w in (.1, .2, .3, .5): F[f'half graph half groups + {w} counts'] = lambda o, w=w: .5 * o['G'] + .5 * o['S'] + w * o['C']
    for w in (.3, .5, .7, .8): F[f'{w} graph + {1 - w:.1f} syng groups'] = lambda o, w=w: w * o['G'] + (1 - w) * o['S']
    for T in (4, 6, 8, 12): F[f'counts / {T}'] = lambda o, T=T: o['C'] / T
    return F
def syng():
    F = {'groups': lambda o: o['S'], 'counts / 6': lambda o: o['C'] / 6}
    for a in (.25, .5, .75, 1): 
        for w in (.03, .05, .08, .12, .17, .25, .4): F[f'{a} groups + {w} counts'] = lambda o, a=a, w=w: a * o['S'] + w * o['C']
    return F
def region(a):
    f, mode, grid = a; d = pickle.load(open(f, 'rb')); F = globals()[grid](); both = mode == 'both'; H = len(d['gn'] if both else d['sn']); I, J = np.triu_indices(H); G = np.exp(-(d['shG'] if both else d['shS']) * 1000); R = np.zeros((len(F), 4, 2), int); y = d['y']; HS = len(d['sn']); pos = np.full((HS, HS), 0); iu = np.triu_indices(HS); pos[iu] = np.arange(len(iu[0])); pos = np.maximum(pos, pos.T); none = (y[I] < 0) | (y[J] < 0) if both else None; at = pos[np.maximum(y, 0)[I], np.maximum(y, 0)[J]] if both else None; who = d['who'][0 if both else 1]
    for q, t in enumerate(u.TESTS):
        for p, o in d['t'][t].items():
            hi = o['hG' if both else 'hS']; cos = o['cG' if both else 'cS']
            for z in (0, 1):
                S, C = o['S'][z].astype(float), o['C'].astype(float)
                if both:
                    S, C = S[at], C[at]
                    for x in (S, C):
                        if none.any(): x[none] = x[~none & np.isfinite(x)].min()
                    V = dict(G=o['G'][z].astype(float), S=S, C=C, n=o['n'])
                else: V = dict(S=np.where(d['allow'], S, -np.inf), C=np.where(d['allow'], C, -np.inf), n=o['n'], G=S)
                own = (who[I] == p) | (who[J] == p) if z else None
                for k, f in enumerate(F.values()):
                    v = f(V) + 0.; v[np.isnan(v)] = -np.inf
                    if z: v[own] = -np.inf
                    R[k, q, z] += hi[choose(v, I, J, G, cos)]
    return R
if __name__ == '__main__':
    fo, mode, grid, n, out = sys.argv[1:]; t0 = time.time(); K = list(globals()[grid]()); fs = sorted(glob.glob(f'{fo}/*.pkl'), key=os.path.getsize)[::-1]
    with ProcessPoolExecutor(int(n)) as ex: S = sum(ex.map(region, [(f, mode, grid) for f in fs]))
    with open(out, 'w') as f:
        for h in (f, sys.stdout):
            print('rule', '1X', '2X', '5X', '30X', 'sum', 'out_1X', 'out_2X', 'out_5X', 'out_30X', 'out_sum', sep='\t', file=h)
            for k, r in zip(K, S): print(k, *r[:, 0], r[:, 0].sum(), *r[:, 1], r[:, 1].sum(), sep='\t', file=h)
    print(f'{len(fs)} regions, {time.time() - t0:.0f} s')
