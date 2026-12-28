#!/usr/bin/env python3
"""One region: nodes where the called and the true pair have other copies, with the observed coverage in units of one haplotype. Usage: why2.py INPUT TEST REGION [PEOPLE]"""
import sys, numpy as np, ev, pp
inp, t, r = sys.argv[1:4]; R = ev.load(inp, t, r); U, s, z = pp.reads(R); lam, n = pp.depth(R); I, J = R.I, R.J; N = np.zeros((len(R.samples), len(U))); np.add.at(N, (s, z['a']), 1); S = N @ np.log(U[:, I].astype(float) + U[:, J] + .01) - .75 * lam[:, None] * (R.len[I] + R.len[J]) / 150; o = ev.pick(S, 1e-9)
g = np.load(f'{ev.D}/cache/gfa/{inp}/{r}.npz'); nd = R.isnode; M = R.M[:, nd].astype(int); L = R.length[nd]; k = R.kept[nd]; q = 0
print(r, 'candidates', len(R.names), 'nodes', nd.sum(), 'lengths of the candidates: percentiles 0 10 50 90 100', np.percentile(R.len, [0, 10, 50, 90, 100]))
for i in range(len(o)):
    a, b = R.truth[i]; x, y = R.q[:, a].argmax(), R.q[:, b].argmax(); p = o[i]
    if R.good[i, p] == 2: continue
    q += 1; c1 = M[x] + M[y]; c2 = M[I[p]] + M[J[p]]; d = np.flatnonzero(c1 != c2); print(R.samples[i], 'depth', round(lam[i], 1), 'length true', R.len[x] + R.len[y], 'called', R.len[I[p]] + R.len[J[p]], 'QV', np.round([R.q[I[p], a], R.q[J[p], b], R.q[I[p], b], R.q[J[p], a]], 1), 'nodes that differ', len(d))
    for lab, sel in (('more in the true pair', c1 > c2), ('more in the called pair', c1 < c2)):
        for nm, z2 in (('GRCh38', g['ref'] > 0), ('not GRCh38', g['ref'] == 0)):
            w = sel & z2; e = (L * abs(c1 - c2))[w].sum(); print('   ', lab, nm, 'nodes', w.sum(), 'bases x copies', e, 'coverage / depth', round(float((R.X[i, nd][w] * L[w]).sum() / lam[i] / max(L[w].sum(), 1)), 2), 'copies true, called', round(float((c1 * L)[w].sum() / max(L[w].sum(), 1)), 2), round(float((c2 * L)[w].sum() / max(L[w].sum(), 1)), 2), 'GC', round(float((g['gc400'] * L)[w].sum() / max(L[w].sum(), 1)), 2), 'masked bases', int(L[w & ~k].sum()), 'low', round(float((g['low'] * L)[w].sum() / max(L[w].sum(), 1)), 2))
    if q >= int(sys.argv[4] if len(sys.argv) > 4 else 5): break
