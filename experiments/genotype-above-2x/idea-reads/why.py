"""Why impg is wrong and what the read rule repairs or spoils: every sample-region of the tune part where the stored rule of impg or the rule "groups" has fewer than two right haplotypes.
Class: "left out" = the called and the true pair hold the same number of copies of every node and edge that impg uses, so they differ only in features that impg leaves out, "used" = they also differ in used features.
Usage: why.py INPUT TAG PROCESSES OUT.tsv   out: one line per sample-region, and per test and class on the screen"""
import collections, os, sys, time
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'NUMBA_NUM_THREADS'): os.environ[v] = '1'
import numpy as np, units as u, grids; h = u.h
from concurrent.futures import ProcessPoolExecutor
def region(a):
    inp, tag, t, r = a; e, q = grids.RULE; T, K = u.table(*e); g = u.Reg(inp, t, r, tag); at = {}; [at.setdefault(x, i) for i, x in enumerate(g.ix)]; O = []
    for s, tr in g.true.items():
        o = g.person(s, (e,), caps=((e, [q]),)); c0 = g.first(o, o['cos'])
        if not o['cap']: continue
        f = o['cap'][(*e, *q)]; c1 = g.first(o, u.risk(f, grids.gain(o))); a, b = int(g.hi[s][c0]), int(g.hi[s][c1])
        if a == b == 2: continue
        if any(x not in g.mat.p or g.mat.p[x] not in at for x in tr): O.append((t, s, r, a, b, 'true pair not among the candidates', *[''] * 8)); continue
        w = tuple(at[g.mat.p[x]] for x in tr); D = lambda c: g.M[list(c)].sum(0) - g.M[list(w)].sum(0); d = D(c0); z = g.at[s]; k = slice(g.ptr[z], g.ptr[z + 1]); row = g.row[g.idx[k]]; n = g.cnt[k]; P = lambda c: T[K[row[:, -1]], row[:, c[0]], row[:, c[1]]]; m = P(w) - P(c0); m1 = P(w) - P(c1)
        O.append((t, s, r, a, b, 'left out' if not d[g.kept].any() else 'used', f'{o["cos"][c0] - o["cos"][w]:.2e}', o['n'], int(n[m > 1].sum()), int(n[m < -1].sum()), round(float((m * n).sum()), 1), round(float((m1 * n).sum()), 1), round(float(f[w] - f[c1]), 1), int(np.abs(d[g.z['isnode'] & ~g.kept] * g.len[g.z['isnode'] & ~g.kept]).sum())))
    return O
if __name__ == '__main__':
    inp, tag, n, out = sys.argv[1:5]; t0 = time.time(); R = [r for r, q in h.part('cmrg-hprc').items() if q == 'tune']; C = ('test', 'sample', 'region', 'right_impg', 'right_rule', 'class', 'cosine_called_minus_true', 'read_pairs', 'pairs_for_true_over_called', 'pairs_against', 'nats_true_over_called_impg', 'nats_true_over_called_rule', 'score_true_minus_called_rule', 'bases_that_differ_left_out')
    with ProcessPoolExecutor(int(n)) as ex: V = [x for v in ex.map(region, [(inp, tag, t, r) for t in u.TESTS for r in R]) for x in v]
    with open(out, 'w') as f: print(*C, sep='\t', file=f); [print(*x, sep='\t', file=f) for x in V]
    print('test class sample_regions_where_impg_is_wrong repaired_all repaired_one_more same worse | median read pairs for and against the true pair, median nats | tie of the cosine (under 1e-10)')
    for t in u.TESTS:
        for c in ('left out', 'used', 'true pair not among the candidates'):
            x = [v for v in V if v[0] == t and v[5] == c and v[3] < 2]; y = [v for v in x if v[8] != '']
            if x: print(t, c, len(x), sum(v[4] == 2 for v in x), sum(v[3] < v[4] < 2 for v in x), sum(v[4] == v[3] for v in x), sum(v[4] < v[3] for v in x), '|', *(np.median([float(v[k]) for v in y]) if y else '-' for k in (8, 9, 10)), '|', sum(float(v[6]) < 1e-10 for v in y), sep='\t')
        x = [v for v in V if v[0] == t and v[4] < v[3]]; y = [v for v in x if v[12] != '']; print(t, 'spoiled', len(x), 'reads prefer the called pair', sum(v[11] < 0 for v in y), 'score of the true pair is higher (the choice by expected value took another)', sum(v[12] > 0 for v in y), 'regions', len({v[2] for v in x}), collections.Counter(v[2] for v in x).most_common(4), sep='\t')
    print(f"[{time.strftime('%F %T %Z')}] {inp} {tag}: {len(V)} sample-regions in {out}, {time.time() - t0:.0f} s")
