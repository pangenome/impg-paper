#!/usr/bin/env python3
"""SYNG: the person-regions that the likelihood of mate pairs still gets wrong (tune), with the parts of the difference between the called pair and the best pair, reads split by hidden syncmer. Usage: left3.py PROCESSES DELTA E Q PART   Out: tables/left3.syng.tsv"""
import collections, sys, numpy as np, lab, ties as k
from concurrent.futures import ProcessPoolExecutor
from wread import SWords
DE, E, Q, PA = map(float, sys.argv[2:6])
def job(r):
    R = k.Region('syng', r); W = SWords(R); o = []; L = W.words.sum(0)
    for t in k.TESTS:
        base = R.base(t)[0]; S1, S0, S2, S3, n = W.sums(t, 'pairs', wc=(1, PA, PA)); rho = W.rho(t, 'pairs'); m = (2 * S0 + S2) * np.log(E); S = S1.sum(0) + m.sum(0) - Q * rho[:, None] * L; c = lab.lex(R, t, base, S, DE); hi = R.high(t, c); H = np.maximum(R.hiA, R.hiB)
        for p in np.flatnonzero(R.ok):
            u = np.flatnonzero(H[p] == H[p].max()); q = u[S[p][u].argmax()]; z = c[p]; o.append((k.DEPTH[t], r, R.people[p], int(hi[p]), int(H[p].max()), int(L[z]), int(L[q]), *(round(float(v), 1) for v in (S1[0, p, z] - S1[0, p, q], S1[1, p, z] - S1[1, p, q], m[0, p, z] - m[0, p, q], m[1, p, z] - m[1, p, q], -Q * rho[p] * (L[z] - L[q]), S[p, z] - S[p, q])), round(float(base[p].max() - base[p, q]), 5), round(float(n[:, p].sum() / (rho[p] * L[q])), 3), round(float(W.T[1][R.i[q]] / W.T[:, R.i[q]].sum()), 3)))
    return o
if __name__ == '__main__':
    with ProcessPoolExecutor(int(sys.argv[1])) as ex: rows = [x for v in ex.map(job, k.part('tune')) for x in v]
    with open(f'{k.O}/tables/left3.syng.tsv', 'w') as f: print('depth region person right best_possible starts_called starts_best d_held d_held_hidden d_missing d_missing_hidden d_length d_total cosine_gap observed_over_expected hidden_share'.replace(' ', '\t'), file=f); [print(*x, sep='\t', file=f) for x in rows if x[3] < 2]
    for d in ('1X', '2X', '5X', '30X'):
        q = [x for x in rows if x[0] == d]; w = [x for x in q if x[3] < x[4]]; c = collections.Counter(); [c.update({x[1]: x[4] - x[3]}) for x in w]; print(d, 'right', sum(x[3] for x in q), 'wrong person-regions', len(w), 'regions', len(c), 'called longer by over 100', sum(x[5] - x[6] > 100 for x in w), 'shorter', sum(x[6] - x[5] > 100 for x in w), 'same likelihood', sum(abs(x[12]) < 1e-3 for x in w), 'best pair less likely by more than 20', sum(x[12] > 20 for x in w), 'lost haplotypes by region', c.most_common(16))
