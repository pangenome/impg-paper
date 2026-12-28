"""Calls of the two fixed rules (grids.fixed: groups, simple), made without the true sequences and without the QVs.
Usage: calls.py INPUT TAG PROCESSES PART [TEST...]   PART = tune, hold or all (hold and all only with HOLD=yes), by default the four CMRG tests
Out: calls/RULE.INPUT.TEST.PART.tsv (CALLS = another folder): test, sample, region, name_1, name_2, score (expected number of right haplotypes of the pair, 0 to 2, or the cosine when the person has no reads). name_1 = the candidate with the higher cosine alone"""
import os, sys, time
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'NUMBA_NUM_THREADS'): os.environ[v] = '1'
from concurrent.futures import ProcessPoolExecutor
import units as u, grids; h = u.h; NAMES = ('groups', 'simple')
def region(a):
    inp, tag, t, r = a; F, etas, _, caps = grids.fixed(); g = u.Reg(inp, t, r, tag, truth=False); O = {n: [] for n in NAMES}
    for s in g.people:
        o = g.person(s, etas, caps=caps)
        for n in NAMES: f = F[n](o); i, j = g.first(o, f); O[n].append((t, s, r, g.names[i], g.names[j], f'{max(f[i, j], f[j, i]):.6f}'))
    return O
if __name__ == '__main__':
    inp, tag, n, part = sys.argv[1:5]; assert part == 'tune' or os.environ.get('HOLD') == 'yes'; t0 = time.time()
    with ProcessPoolExecutor(int(n)) as ex:
        for t in sys.argv[5:] or u.TESTS:
            R = [r for r, q in h.part(t).items() if part in (q, 'all')]; V = list(ex.map(region, [(inp, tag, t, r) for r in R]))
            for k in NAMES:
                with open(f"{os.environ.get('CALLS', u.D + '/calls')}/{k}.{inp}.{t}.{part}.tsv", 'w') as f: print('test', 'sample', 'region', 'name_1', 'name_2', 'score', sep='\t', file=f); [print(*x, sep='\t', file=f) for v in V for x in v[k]]
            print(f"[{time.strftime('%F %T %Z')}] {inp} {tag} {t} {part}: {len(R)} regions, {sum(len(v[NAMES[0]]) for v in V)} calls per rule, {time.time() - t0:.0f} s", flush=True)
