"""Wrong calls of one rule: where they are, and what separates the called from the true pair (the truth is read here only to describe the errors, never to choose a pair).
Usage: errors.py INPUT TAG PROCESSES ETA KAPPA OUT.tsv [PART]"""
import os, sys, time
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'NUMBA_NUM_THREADS'): os.environ[v] = '1'
import numpy as np, collections
from concurrent.futures import ProcessPoolExecutor
import units as u; h = u.h; loc = {t: h.stored(t)['locityper'] for t in u.TESTS}
def region(a):
    inp, tag, r, e, k = a; T = {e: u.table(e)}; res = []
    for t in u.TESTS:
        g = u.Reg(inp, t, r, tag); at = {}
        for i, x in enumerate(g.ix): at.setdefault(x, i)
        for s, tr in g.true.items():
            o = g.person(s, (e,), tables=T); f = o['ll'][e] - k * o['lam'] * o['L']; c = g.first(o, f); b = g.first(o, o['cos']); q = [at.get(g.mat.p[x]) if x in g.mat.p else None for x in tr]; v = loc[t][s, r]; lo = sum(x > 33 for x in v[2:]) if v else 0; hi = int(g.hi[s][c])
            if hi == 2: continue
            if None in q: res.append((t, r, s, hi, int(g.hi[s][b]), lo, 'true haplotype is no candidate', *(['.'] * 9))); continue
            i, j = q; res.append((t, r, s, hi, int(g.hi[s][b]), lo, 'scored', round(f[c] - f[i, j], 2), round(o['ll'][e][c] - o['ll'][e][i, j], 2), round(-k * o['lam'] * (o['L'][c] - o['L'][i, j]), 2), int(o['L'][c] - o['L'][i, j]), int(g.L[i]), int(g.L[j]), round(o['depth'], 2), o['n'], int((f > f[i, j] + 1e-6).sum() // 2)))
    return res
if __name__ == '__main__':
    inp, tag, n, e, k, out = sys.argv[1:7]; part = sys.argv[7] if len(sys.argv) > 7 else 'tune'; assert part == 'tune' or os.environ.get('HOLD') == 'yes'; R = sorted((r for r, q in h.part('cmrg-hprc').items() if q == part), key=lambda r: int(r.split('_')[1]) - int(r.split('_')[2]))
    u.pairs(np.zeros((1, 3), 'u1'), np.zeros(1, 'i4'), np.ones(1, 'i4'), *u.table(.1))
    with ProcessPoolExecutor(int(n)) as ex: V = [x for v in ex.map(region, [(inp, tag, r, float(e), float(k)) for r in R]) for x in v]
    H = 'test region sample right right_impg right_locityper state gap gap_reads gap_length bases_more length_1 length_2 depth pairs_of_reads better_pairs'.split()
    with open(out, 'w') as f: print(*H, sep='\t', file=f); [print(*x, sep='\t', file=f) for x in V]
    for t in u.TESTS:
        W = [x for x in V if x[0] == t]; S = [x for x in W if x[6] == 'scored']; print(f'\n{t}: {len(W)} wrong sample-regions, {sum(2 - x[3] for x in W)} haplotypes, impg wrong there {sum(x[4] < 2 for x in W)}, Locityper wrong there {sum(x[5] < 2 for x in W)}, true haplotype no candidate {len(W) - len(S)}')
        print('  called pair equal to the true one for the score (gap under 0.01)', sum(abs(x[7]) < .01 for x in S), '| won by the reads', sum(x[8] > .01 and x[9] <= .01 for x in S), '| won by the length', sum(x[9] > .01 and x[8] <= .01 for x in S), '| by both', sum(x[9] > .01 and x[8] > .01 for x in S), '| gap quantiles 10 50 90', np.percentile([x[7] for x in S], [10, 50, 90]).round(2).tolist() if S else '')
        c = collections.Counter(); [c.update({x[1]: 2 - x[3]}) for x in W]; lo = collections.Counter(); [lo.update({x[1]: 2 - x[5]}) for x in W]; print('  regions', len(c), 'worst (haplotypes wrong, of them with Locityper):', ', '.join(f'{r} {k} {lo[r]}' for r, k in c.most_common(12)))
