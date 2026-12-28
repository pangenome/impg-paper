#!/usr/bin/env python3
"""Does the fast evaluation give back the stored counts of the present impg? Tune regions only. Usage: base.py PROCESSES INPUT..."""
import collections, csv, sys, time, numpy as np
from concurrent.futures import ProcessPoolExecutor
import ties as k
def job(a):
    inp, r = a; R = k.Region(inp, r); o = []
    for t in k.TESTS:
        c, own, d = R.base(t); p = R.pick(c, R.prior(t)); o.append((inp, t, r, R.high(t, p), [(R.people[s], R.names[R.i[x]], R.names[R.j[x]]) for s, x in enumerate(p)], (c >= c.max(1, keepdims=True) - k.EPS).sum(1)))
    return o
if __name__ == '__main__':
    R = k.part('tune'); t0 = time.time()
    with ProcessPoolExecutor(int(sys.argv[1])) as ex: rows = [x for v in ex.map(job, [(i, r) for i in sys.argv[2:] for r in R]) for x in v]
    print('regions', len(R), 'seconds', round(time.time() - t0, 1))
    for i in sys.argv[2:]:
        for t in k.TESTS:
            S = k.h.stored(t)[k.PROG[i]]; q = [x for x in rows if x[:2] == (i, t)]; new = sum(int(x[3][x[3] >= 0].sum()) for x in q); H = k.h.score(t, {(p, x[2]): (a, b) for x in q for p, a, b in x[4]}); m = {r for r in R}; own = sum(v == 'own' for v in H.values())
            old = k.h.count({z: v and v[2:] for z, v in S.items() if z[1] in m}); mat = lambda n, r: k.h.mat('cmrg-hprc', r).ix(n); same = sum(S[p, x[2]] is not None and sorted((mat(a, x[2]) or -1, mat(b, x[2]) or -1)) == sorted((mat(S[p, x[2]][0], x[2]) or -1, mat(S[p, x[2]][1], x[2]) or -1)) for x in q for p, a, b in x[4] if (p, x[2]) in S)
            print(i, k.DEPTH[t], 'person-regions', len(H), 'same pair as the stored call', same, 'high stored', old['high'], 'fast', new, 'harness', k.h.count(H)['high'], 'own', own, 'more than one pair in the tie', sum(int((x[5] > 1).sum()) for x in q), flush=True)
