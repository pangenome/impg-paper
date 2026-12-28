#!/usr/bin/env python3
"""The person-regions that near ties with the likelihood of mate pairs still get wrong (tune). Usage: left2.py PROCESSES INPUT DELTA E Q  Out: tables/left2.INPUT.tsv"""
import collections, sys, numpy as np, lab, ties as k
from concurrent.futures import ProcessPoolExecutor
from wread import Words
inp, DE, E, Q = sys.argv[2], *map(float, sys.argv[3:6])
def job(r):
    R = k.Region(inp, r); W = Words(R); o = []; L = W.words.sum(0)
    for t in k.TESTS:
        base = R.base(t)[0]; S1, S0, S2, S3, n = W.sums(t, 'pairs'); rho = W.rho(t, 'pairs'); m = (2 * S0.sum(0) + S2.sum(0)) * np.log(E); S1 = S1.sum(0); S = S1 + m - Q * rho[:, None] * L; c = lab.lex(R, t, base, S, DE); hi = R.high(t, c); H = np.maximum(R.hiA, R.hiB)
        for p in np.flatnonzero(R.ok):
            u = np.flatnonzero(H[p] == H[p].max()); q = u[S[p][u].argmax()]; z = c[p]; qa = [float(R.q[R.row[x]][R.tr[p]].max()) for x in (R.i[z], R.j[z])]; o.append((k.DEPTH[t], r, R.people[p], int(hi[p]), int(H[p].max()), int(L[z]), int(L[q]), *(round(float(v), 1) for v in (S1[p, z] - S1[p, q], m[p, z] - m[p, q], -Q * rho[p] * (L[z] - L[q]), S[p, z] - S[p, q])), round(float(base[p].max() - base[p, q]), 5), round(float(n[:, p].sum() / (rho[p] * L[q])), 3), round(min(qa), 1), R.names[R.i[z]].split('#')[0] + '#' + R.names[R.i[z]].split('#')[1] + ',' + R.names[R.j[z]].split('#')[0] + '#' + R.names[R.j[z]].split('#')[1]))
    return o
if __name__ == '__main__':
    with ProcessPoolExecutor(int(sys.argv[1])) as ex: rows = [x for v in ex.map(job, k.part('tune')) for x in v]
    lo, sy = ({t: k.h.stored(t)[p] for t in k.TESTS} for p in ('locityper', 'syng')); T = {v: a for a, v in k.DEPTH.items()}; g = lambda v: 0 if v is None else sum(x > 33 for x in v[2:])
    with open(f'{k.O}/tables/left2.{inp}.tsv', 'w') as f:
        print('depth region person right best_possible words_called words_best d_held d_missing d_length d_total cosine_gap observed_over_expected lowest_QV called locityper syng'.replace(' ', '\t'), file=f); [print(*x, g(lo[T[x[0]]][x[2], x[1]]), g(sy[T[x[0]]][x[2], x[1]]), sep='\t', file=f) for x in rows if x[3] < 2]
    for d in ('1X', '2X', '5X', '30X'):
        q = [x for x in rows if x[0] == d]; w = [x for x in q if x[3] < x[4]]; c = collections.Counter(x[1] for x in w); lc = collections.Counter(); [lc.update({x[1]: g(lo[T[d]][x[2], x[1]]) - x[3]}) for x in q]
        print(d, 'person-regions', len(q), 'right haplotypes', sum(x[3] for x in q), 'wrong person-regions', len(w), 'called pair over 100 words more', sum(x[5] - x[6] > 100 for x in w), 'fewer', sum(x[6] - x[5] > 100 for x in w), 'Locityper more right there', sum(g(lo[T[d]][x[2], x[1]]) > x[3] for x in w), 'SYNG', sum(g(sy[T[d]][x[2], x[1]]) > x[3] for x in w), 'outside of the group', sum(x[11] > DE for x in w), 'QV of the wrong haplotype 23-33', sum(23 < x[13] <= 33 for x in w), 'below 17', sum(x[13] <= 17 for x in w)); print('   wrong person-regions by region', c.most_common(12)); print('   regions where Locityper has more', sum(v > 0 for v in lc.values()), 'sum', sum(v for v in lc.values() if v > 0), lc.most_common(10), 'fewer', sum(v < 0 for v in lc.values()), sum(v for v in lc.values() if v < 0))
