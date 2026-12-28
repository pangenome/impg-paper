"""Groups of read pairs of one region: count, expected count for the true pair and for the called pair (cap 50), misfit. To understand errors, tune regions only.
groups.py INPUT TEST REGION PEOPLE C"""
import os, sys
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'NUMBA_NUM_THREADS'): os.environ[v] = '1'
import numpy as np, units as u; h = u.h
inp, t, r, n, C = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), float(sys.argv[5]); assert h.part('cmrg-hprc')[r] == 'tune'; e = (1e-3, .25); T = {e: u.table(*e)}; g = u.Reg(inp, t, r); at = {}
for i, x in enumerate(g.ix): at.setdefault(x, i)
k = 0
for s, tr in g.true.items():
    o = g.person(s, (e,), tables=T, caps=[(e, [(1, C, 0, 10), (1, 0, 0, 0)])]); f = o['cap'][(*e, 1, C, 0, 10)]; c = g.first(o, f); b = g.first(o, o['cap'][(*e, 1, 0, 0, 0)])
    if g.hi[s][c] == 2 and n < 99: continue
    k += 1
    if k > n: break
    i, j = (at[g.mat.p[x]] for x in tr); a = g.at[s]; idx, cnt = g.idx[g.ptr[a]:g.ptr[a + 1]], g.cnt[g.ptr[a]:g.ptr[a + 1]]; tr_, tp, ti, tn = g.tile; hr = u.group(g.row[idx]); key, inv = np.unique(np.concatenate([hr, g.tile_all]), return_inverse=True); gr, gt = inv[:len(hr)], inv[len(hr):]
    E = np.zeros((len(key), g.H)); [np.add.at(E[:, q], gt[ti[tp[q]:tp[q + 1]]], tn[tp[q]:tp[q + 1]]) for q in range(g.H)]; N = np.bincount(gr, cnt, len(key)); lv = np.zeros((len(key), g.H), int); lv[gr] = u.LEV[g.row[idx][:, :-1]]; lv[gt] = u.LEV[tr_[:, :-1]]
    lam = o['lam']; mu = lam * (E[:, i] + E[:, j]); mc = lam * (E[:, c[0]] + E[:, c[1]]); D = np.where(N > 0, N * np.log(np.maximum(N, 1e-9) / np.maximum(mu, .5)) - N + mu, mu); q = np.argsort(-D)[:14]
    print(f"\n{s}: true {i},{j} right {g.hi[s][i, j]}, called with cap {c[0]},{c[1]} right {g.hi[s][c]}, without cap {b[0]},{b[1]} right {g.hi[s][b]}; score of the called minus the true pair {f[c] - f[i, j]:.1f}, without cap {o['cap'][(*e, 1, 0, 0, 0)][c] - o['cap'][(*e, 1, 0, 0, 0)][i, j]:.1f}; depth {o['depth']:.1f}, lam {lam:.4f}, pairs of reads {o['n']}, expected for the true pair {mu.sum():.0f}, lengths {g.L[i]:.0f} {g.L[j]:.0f}")
    print('  group: reads, expected true pair, expected called pair, misfit, candidates with the group, copies true, copies called, positions per copy')
    for x in q: print('  ', int(N[x]), round(mu[x], 1), round(mc[x], 1), round(D[x], 1), int((lv[x] > 0).sum()), (int(lv[x, i]), int(lv[x, j])), (int(lv[x, c[0]]), int(lv[x, c[1]])), int(E[x].max()))
