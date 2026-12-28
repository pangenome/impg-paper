#!/usr/bin/env python3
"""Wrong sample-regions of the point likelihood with the two mates together (eps .01, weight of the expected reads .75), tune regions: terms of the best right pair against the called pair. Usage: why3.py INPUT TEST PROCESSES"""
import sys, collections, numpy as np, ev, pp, pp3
def one(a):
    t, r = a; R = ev.load(sys.argv[1], t, r); U, s, z = pp.reads(R); lam, n = pp.depth(R); I, J = R.I, R.J; a1, a2, F = pp3.group(U, s, z, len(R.samples)); A = pp3.frag_ll(U, a1, a2, F, I, J, .01); B = -.375 * lam[:, None] * (R.len[I] + R.len[J]) / 150; S = A + B; o = ev.pick(S, 1e-9); out = []; top = R.good.max(1)
    for q in range(len(o)):
        w = np.where(R.good[q] == top[q], S[q], -np.inf); t2 = w.argmax(); p = o[q]; out.append((r, R.samples[q], int(R.good[q, p]), int(top[q]), A[q, t2] - A[q, p], B[q, t2] - B[q, p], R.len[I[t2]] + R.len[J[t2]] - R.len[I[p]] - R.len[J[p]], int((S[q] > S[q, t2]).sum()), float(lam[q]), float(np.median(R.len))))
    return out
if __name__ == '__main__':
    from concurrent.futures import ProcessPoolExecutor
    t = sys.argv[2]; P = ev.harness.part(t)
    with ProcessPoolExecutor(int(sys.argv[3])) as ex: rows = [x for v in ex.map(one, [(t, r) for r in P if P[r] == 'tune']) for x in v]
    W = [x for x in rows if x[2] < x[3]]; print('right', sum(x[2] for x in rows), 'of', sum(x[3] for x in rows), 'wrong sample-regions', len(W)); c = collections.Counter(('reads for called' if x[4] < -1e-6 else 'reads equal' if x[4] < 1e-6 else 'reads for right', 'length for called' if x[5] < -1e-6 else 'length equal' if x[5] < 1e-6 else 'length for right') for x in W); [print(*k, v, sep='\t') for k, v in c.most_common()]
    by = collections.Counter(x[0] for x in W); print('regions with a wrong call', len(by), by.most_common(25)); print('margin (called - right pair), percentiles 10 25 50 75 90', np.round(np.percentile([-x[4] - x[5] for x in W], [10, 25, 50, 75, 90]), 2))
    if t == 'cmrg-hprc': print('region person right possible reads_right-called length_right-called bases_right-called pairs_above depth median_length'.replace(' ', '\t')); [print(*(f'{y:.2f}' if isinstance(y, float) else y for y in x), sep='\t') for x in sorted(W, key=lambda x: (x[0], x[1]))]
