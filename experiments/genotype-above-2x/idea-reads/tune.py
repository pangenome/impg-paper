"""Right haplotypes of many rules at once on one part of the regions (tune by default) for the four depths of the 38 people, with the person in the panel (in) and without (out).
Usage: tune.py INPUT TAG PROCESSES OUT.tsv GRID [PART]   GRID = name of a function of grids.py that gives {rule: function of the parts of Reg.person}, the etas and alpha
Out: one line per rule: right haplotypes at 1X 2X 5X 30X, sample-regions repaired and spoiled against impg, right haplotypes without the sequences of the person. Last line: the best pair of the candidates
OUT.npz: the same counts per person and region (rules, keys, in and out)"""
import os, sys, time
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'NUMBA_NUM_THREADS'): os.environ[v] = '1'
import numpy as np, collections
from concurrent.futures import ProcessPoolExecutor
import units as u, grids; h = u.h
def region(a):
    inp, tag, r, grid = a; F, etas, alpha, *caps = getattr(grids, grid)(); caps = caps[0] if caps else (); etas = tuple(etas) + tuple(e for e, _ in caps if e not in etas); T = {e: u.table(*(e if isinstance(e, tuple) else (e, alpha))) for e in etas}; res = {}
    for t in u.TESTS:
        g = u.Reg(inp, t, r, tag)
        for s in g.true:
            v = []
            for out in (False, True):
                o = g.person(s, etas, tables=T, out=out, caps=caps); v.append([g.hi[s][g.first(o, f(o))] for f in (lambda o: o['cos'], *F.values())] + [g.hi[s][np.ix_(o['c'], o['c'])].max()])
            res[t, s, r] = v
    return res
if __name__ == '__main__':
    inp, tag, n, out, grid = sys.argv[1:6]; part = sys.argv[6] if len(sys.argv) > 6 else 'tune'; assert part == 'tune' or os.environ.get('HOLD') == 'yes'; t0 = time.time(); R = sorted((r for r, q in h.part('cmrg-hprc').items() if q == part), key=lambda r: int(r.split('_')[1]) - int(r.split('_')[2])); F = getattr(grids, grid)()[0]
    u.pairs(np.zeros((1, 3), 'u1'), np.zeros(1, 'i4'), np.ones(1, 'i4'), *u.table(.1)); u.capped(np.zeros((1, 3), 'u1'), np.zeros(1, 'i4'), np.ones(1, 'i4'), np.zeros(1, 'i8'), 1, np.ones((1, 2)), np.ones(1), *u.table(.1), 1., np.ones((1, 6))); V = {}
    with ProcessPoolExecutor(int(n)) as ex:
        for x in ex.map(region, [(inp, tag, r, grid) for r in R]): V.update(x)
    K = ['impg', *F, 'best pair of the candidates']; Q = sorted(V); np.savez_compressed(out.replace('.tsv', '.npz'), rules=np.array(K), keys=np.array(Q), inside=np.array([V[k][0] for k in Q], 'i1'), outside=np.array([V[k][1] for k in Q], 'i1')); A = {t: np.array([v[0] for k, v in V.items() if k[0] == t]) for t in u.TESTS}; B = {t: np.array([v[1] for k, v in V.items() if k[0] == t]) for t in u.TESTS}; d = [u.DEP[t] for t in u.TESTS]
    with open(out, 'w') as f:
        print('rule', *d, *(f'rep_{x}' for x in d), *(f'spo_{x}' for x in d), *(f'out_{x}' for x in d), sep='\t', file=f)
        for i, k in enumerate(K): print(k, *(int(A[t][:, i].sum()) for t in u.TESTS), *(int((A[t][:, i] > A[t][:, 0]).sum()) for t in u.TESTS), *(int((A[t][:, i] < A[t][:, 0]).sum()) for t in u.TESTS), *(int(B[t][:, i].sum()) for t in u.TESTS), sep='\t', file=f)
    print(f"[{time.strftime('%F %T %Z')}] {inp} {tag} {grid} {part}: {len(R)} regions, {[len(A[t]) for t in u.TESTS]} sample-regions, {len(K)} rules, {time.time() - t0:.0f} s"); print(open(out).read())
