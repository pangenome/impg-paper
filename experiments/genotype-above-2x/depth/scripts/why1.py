#!/usr/bin/env python3
"""Wrong sample-regions of the point likelihood on the tune regions: reads and length term of the true pair against the called pair. Usage: why1.py INPUT TEST PROCESSES"""
import sys, collections, numpy as np, ev, pp
def rules(R):
    U, s, z = pp.reads(R); lam, n = pp.depth(R); I, J = R.I, R.J; L2 = (R.len[I] + R.len[J]) / 150.; N = np.zeros((len(R.samples), len(U))); np.add.at(N, (s, z['a']), 1)
    A = N @ np.log(U[:, I].astype(float) + U[:, J] + .01); B = -.75 * lam[:, None] * L2; o = ev.pick(A + B, 1e-9); g = R.good; out = []; top = g.max(1)
    for q in range(len(o)):
        a, b = R.truth[q]; qq = R.q[R.I][:, a] * 0; sc = np.maximum(R.q[I, a] + R.q[J, b], R.q[I, b] + R.q[J, a]); sc[g[q] < top[q]] = -1; t = np.flatnonzero(sc == sc.max()); t = t[np.argmax((A + B)[q, t])]; p = o[q]
        out.append((R.region, R.samples[q], int(g[q, p]), int(top[q]), A[q, t] - A[q, p], B[q, t] - B[q, p], R.len[I[t]] + R.len[J[t]] - R.len[I[p]] - R.len[J[p]], int(N[q].sum()), float(lam[q]), float(np.median(R.len))))
    return {'x': (np.array(o), out)}
def one(a): t, r = a; R = ev.load(sys.argv[1], t, r); return rules(R)['x'][1]
if __name__ == '__main__':
    from concurrent.futures import ProcessPoolExecutor
    t = sys.argv[2]; P = ev.harness.part(t)
    with ProcessPoolExecutor(int(sys.argv[3])) as ex: rows = [x for v in ex.map(one, [(t, r) for r in P if P[r] == 'tune']) for x in v]
    print('highest possible', sum(x[3] for x in rows), 'right', sum(x[2] for x in rows), 'of', 2 * len(rows)); W = [x for x in rows if x[2] < x[3]]; print('wrong sample-regions', len(W))
    c = collections.Counter(('reads for called' if x[4] < -1e-6 else 'reads equal' if x[4] < 1e-6 else 'reads for true', 'length for called' if x[5] < -1e-6 else 'length equal' if x[5] < 1e-6 else 'length for true') for x in W); [print(*k, v, sep='\t') for k, v in c.most_common()]
    by = collections.Counter(x[0] for x in W); print('regions with a wrong call', len(by), by.most_common(25))
    print('region person right possible reads_true-called length_true-called bases_true-called reads lambda median_length'.replace(' ', '\t')); [print(*(f'{y:.2f}' if isinstance(y, float) else y for y in x), sep='\t') for x in sorted(W, key=lambda x: (x[0], x[1]))]
