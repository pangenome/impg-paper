#!/usr/bin/env python3
"""Do the calls depend on the order of the candidates? The rule points again with the pairs in the opposite order: calls that change and right haplotypes. Usage: order.py PART INPUT PROCESSES TEST..."""
import sys, numpy as np, depth, ev
from concurrent.futures import ProcessPoolExecutor
H = ev.harness
def one(a):
    inp, t, r, d = a; R = depth.load(inp, t, r, d); LL, tau, _, _ = depth.points(R); s = depth.near(R); n = len(R.I) - 1; o = {}
    for q, p in enumerate(R.samples): c, _ = depth.call(LL[q], R.I, R.J, s, tau); b, _ = depth.call(LL[q][::-1], R.I[::-1], R.J[::-1], s, tau); b = n - b; o[p, r] = tuple((R.names[R.I[x]], R.names[R.J[x]]) for x in (c, b))
    return o
if __name__ == '__main__':
    part, inp, n = sys.argv[1], sys.argv[2], int(sys.argv[3]); print('part', 'input', 'test', 'haplotypes', 'right, order of depth.py', 'right, opposite order', 'calls with other names', sep='\t')
    for t in sys.argv[4:]:
        P = H.part(t); T = H.truth(t); reg = [r for r in P if part in ('all', P[r])]
        with ProcessPoolExecutor(n) as ex:
            W = dict((r, d) for r, _, d in ex.map(depth.core, [(inp, t, r) for r in P])); person = {s: float(np.median([d[s] for d in W.values() if d and s in d])) for s in next(d for d in W.values() if d)}; O = {}
            for o in ex.map(one, [(inp, t, r, W[r] or person) for r in reg]): O.update(o)
        O = {k: v for k, v in O.items() if k in T}; q = [H.score(t, {k: v[x] for k, v in O.items()}) for x in (0, 1)]; hi = lambda v: 0 if v is None or v == 'own' else sum(x > 33 for x in v); print(part, inp, t, 2 * len(O), *(sum(map(hi, y.values())) for y in q), sum(sorted(a) != sorted(b) for a, b in O.values()), sep='\t', flush=True)
