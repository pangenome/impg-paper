#!/usr/bin/env python3
"""The group of pairs within DELTA of the highest score of impg (tune regions): size, how often it holds a better pair than the call, the right haplotypes with the best pair of the group (oracle), and which mask hides the difference between the call and that better pair.
Usage: group.py PROCESSES INPUT..."""
import collections, sys, time, numpy as np
from concurrent.futures import ProcessPoolExecutor
import ties as k
DEL = (1e-10, 1e-6, 1e-5, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2)
def job(a):
    inp, r = a; R = k.Region(inp, r); o = []; nn = int(R.isnode.sum()); hid = ~R.kept
    for t in k.TESTS:
        c, own, d = R.base(t); call = R.pick(c, R.prior(t)); hi = R.high(t, call); top = c.max(1, keepdims=True); H = np.maximum(R.hiA, R.hiB)
        for s in np.flatnonzero(R.ok):
            row = [inp, t, r, R.people[s], int(hi[s]), int(H[s].max()), []]
            for e in DEL: g = c[s] >= top[s] - e; row[6].append((int(g.sum()), int(H[s][g].max()), float((H[s][g] == H[s][g].max()).mean())))
            g = np.flatnonzero(c[s] >= top[s] - k.EPS); u = g[H[s][g] == H[s][g].max()]; why = '-'
            if H[s][g].max() > hi[s]:   # better pair of the tie with the smallest difference to the call
                D = R.M[R.i[u]] + R.M[R.j[u]] - R.M[R.i[call[s]]] - R.M[R.j[call[s]]]; q = np.abs(D).sum(1).argmin(); f = np.flatnonzero(D[q]); n = f[f < nn]
                if R.inp == 'syng': why = 'syncmer elsewhere' if (hid[f]).any() else 'weight 0 or equal'
                else:
                    lo, cp = (R.low[n] & ~R.copy[n]).any(), (R.copy[n] & ~R.low[n]).any(); bo = (R.copy[n] & R.low[n]).any(); why = 'no hidden node differs' if not (lo or cp or bo) else '+'.join(x for x, y in (('low complexity', lo), ('copies', cp), ('both', bo)) if y)
            o.append((*row, why))
    return o
if __name__ == '__main__':
    P = k.part('tune')
    with ProcessPoolExecutor(int(sys.argv[1])) as ex: rows = [x for v in ex.map(job, [(i, r) for i in sys.argv[2:] for r in P]) for x in v]
    print('input depth delta person-regions right_today group_median group_mean more_than_one holds_better_than_call oracle_right chance_right'.replace(' ', '\t'))
    for i in sys.argv[2:]:
        for t in k.TESTS:
            q = [x for x in rows if x[0] == i and x[1] == t]
            for n, e in enumerate(DEL): g = [x[6][n] for x in q]; print(i, k.DEPTH[t], e, len(q), sum(x[4] for x in q), int(np.median([y[0] for y in g])), round(np.mean([y[0] for y in g]), 1), sum(y[0] > 1 for y in g), sum(y[1] > x[4] for x, y in zip(q, g)), sum(y[1] for y in g), '', sep='\t')
    print()
    for i in sys.argv[2:]:
        for t in k.TESTS:
            q = [x for x in rows if x[0] == i and x[1] == t]; c = collections.Counter(x[7] for x in q); w = sum(x[4] < x[5] for x in q); print(i, k.DEPTH[t], 'wrong with a better pair in the panel', w, 'better pair in the tie, hidden by:', dict(c.most_common()), 'haplotypes to gain', sum(x[6][0][1] - x[4] for x in q), sep='\t')
