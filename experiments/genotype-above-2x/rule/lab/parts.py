"""Parts of the scores of all pairs, kept on disk for the grids of combo.py: G = read pairs on the graph (rule groups), S = the same on the SYNG reads, C = counts on syncmers, cosines, on the four CMRG depths, tune regions.
Usage: parts.py GRAPH_INPUT TAG_GRAPH TAG_SYNG OUT_FOLDER PROCESSES
Out: OUT_FOLDER/REGION.pkl: names, share (bases that differ, graph and SYNG), y (SYNG row of every graph candidate), per test and person the matrices with the person (0) and without (1), haplotypes over 33 of every pair"""
import os, pickle, sys, time
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'NUMBA_NUM_THREADS'): os.environ[v] = '1'
import numpy as np; from concurrent.futures import ProcessPoolExecutor
import units as u, grids, counts; h = u.h
sys.path.append(f'{h.G}/ideas/two-inputs/scripts'); from common import unify
E, Q = grids.RULE; TB = {E: u.table(*E)}; f4 = lambda m: m.astype('f4')
def full(o, H, key):   # matrix over all candidates, -inf where the person is left out
    m = o['cap'].get((*E, *Q)) if key == 'g' else o['cos']; m = o['cos'] if m is None else m; x = np.full((H, H), -np.inf); x[np.ix_(o['c'], o['c'])] = m; return f4(x[np.triu_indices(H)])
def region(a):
    inp, tg, ts, out, r = a; O = {}
    for t in u.TESTS:
        g, s = u.Reg(inp, t, r, tg), u.Reg('syng', t, r, ts); C = counts.syng(s.z, np.load(f'{counts.W}/cmrg-hprc/{r}.npz')); P = {}
        for p in g.true:
            k = [x.person(p, caps=[(E, [Q])], tables=TB, out=w) for x in (g, s) for w in (False, True)]
            P[p] = dict(G=[full(k[0], g.H, 'g'), full(k[1], g.H, 'g')], S=[full(k[2], s.H, 'g'), full(k[3], s.H, 'g')], cG=full(k[0], g.H, 'c'), cS=full(k[2], s.H, 'c'), C=f4(C[s.people.index(p)]), hG=g.hi[p][np.triu_indices(g.H)], hS=s.hi[p][np.triu_indices(s.H)], n=(k[0]['n'], k[2]['n']))
        O[t] = P
    pickle.dump(dict(gn=g.names, sn=s.names, y=unify(g.names, s.names), shG=g.share, shS=s.share, allow=s.allow[np.triu_indices(s.H)], who=(g.who, s.who), t=O), open(f'{out}/{r}.pkl', 'wb'), 5); return r
if __name__ == '__main__':
    inp, tg, ts, out, n = sys.argv[1:]; os.makedirs(out, exist_ok=True); t0 = time.time(); R = sorted((r for r, q in h.part('cmrg-hprc').items() if q == 'tune'), key=lambda r: int(r.split('_')[1]) - int(r.split('_')[2]))
    with ProcessPoolExecutor(int(n)) as ex:
        for i, r in enumerate(ex.map(region, [(inp, tg, ts, out, r) for r in R])):
            if i % 20 == 0: print(f'{i + 1} regions, {time.time() - t0:.0f} s', flush=True)
    print(f'end {len(R)} regions {time.time() - t0:.0f} s')
