"""Read depth of every tune region at 30X, as the rule estimates it (nodes that every candidate holds once), median over the 38 people, and the regions with the lowest and highest.
Usage: depth.py INPUT TAG PROCESSES"""
import os, sys
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'NUMBA_NUM_THREADS'): os.environ[v] = '1'
import numpy as np, units as u; from concurrent.futures import ProcessPoolExecutor
def one(a): inp, tag, r = a; g = u.Reg(inp, 'cmrg-hprc', r, tag, truth=False); return r, float(np.median([g.person(s)['depth'] for s in g.people]))
if __name__ == '__main__':
    inp, tag, n = sys.argv[1:4]
    with ProcessPoolExecutor(int(n)) as ex: V = sorted(ex.map(one, [(inp, tag, r) for r, q in u.h.part('cmrg-hprc').items() if q == 'tune']), key=lambda x: x[1])
    d = np.array([x for _, x in V]); print(len(V), 'regions, median depth', round(np.median(d), 1), 'quantiles 5 25 75 95 %', *np.round(np.quantile(d, (.05, .25, .75, .95)), 1)); print('lowest', *(f'{r} {x:.1f}' for r, x in V[:8]), sep='\n  '); print('highest', *(f'{r} {x:.1f}' for r, x in V[-5:]), sep='\n  ')
