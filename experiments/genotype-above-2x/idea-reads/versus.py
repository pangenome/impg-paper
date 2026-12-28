"""Where the called pair wins or loses against the true pair: groups of read pairs with the largest difference of their score (reads part and length part). Tune regions only.
versus.py INPUT TEST TAG REGION PEOPLE KAPPA"""
import os, sys
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'NUMBA_NUM_THREADS'): os.environ[v] = '1'
import numpy as np, units as u; h = u.h
inp, t, tag, r, n, kp = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5]), float(sys.argv[6]); assert h.part('cmrg-hprc')[r] == 'tune'; e = (1e-3, .25); T, K = u.table(*e); g = u.Reg(inp, t, r, tag); at = {}; [at.setdefault(x, i) for i, x in enumerate(g.ix)]; k = 0
for s, tr in g.true.items():
    o = g.person(s, (e,)); f = o['ll'][e] - kp * o['lam'] * o['L']; c = g.first(o, f)
    if g.hi[s][c] == 2: continue
    k += 1
    if k > n: break
    i, j = (at[g.mat.p[x]] for x in tr); a = g.at[s]; q = slice(g.ptr[a], g.ptr[a + 1]); idx, cnt = g.idx[q], g.cnt[q]; tr_, tp, ti, tn = g.tile; hr = u.group(g.row[idx]); key, inv = np.unique(np.concatenate([hr, g.tile_all]), return_inverse=True); gr, gt = inv[:len(hr)], inv[len(hr):]; row = g.row[idx]; lv = K[row[:, -1]]
    d = cnt * (T[lv, row[:, c[0]], row[:, c[1]]] - T[lv, row[:, i], row[:, j]]); E = np.zeros((len(key), g.H)); [np.add.at(E[:, y], gt[ti[tp[y]:tp[y + 1]]], tn[tp[y]:tp[y + 1]]) for y in range(g.H)]; l = -kp * o['lam'] * (E[:, c[0]] + E[:, c[1]] - E[:, i] - E[:, j]); R = np.bincount(gr, d, len(key)); N = np.bincount(gr, cnt, len(key))
    S = lambda z: u.VAL[row[:, z]]; m = {y: np.bincount(gr, cnt * S(y), len(key)) / np.maximum(N, 1) for y in (i, j, *c)}
    print(f"\n{s}: true {i},{j}, called {c[0]},{c[1]}, right {g.hi[s][c]}; called minus true {f[c] - f[i, j]:.1f} = reads {R.sum():.1f} + length {l.sum():.1f}; pairs of reads {o['n']}, lengths true {g.L[i]:.0f} {g.L[j]:.0f} called {g.L[c[0]]:.0f} {g.L[c[1]]:.0f}, depth {o['depth']:.1f}")
    rows_for = [(cnt[x], round(float(d[x]), 1), *(round(float(S(y)[x]), 2) for y in (i, j, *c)), round(row[x, -1] * .1, 1)) for x in np.argsort(-np.abs(d))[:12]]; print('  rows of reads with the largest difference (count, difference, fit true, true, called, called, cost of the best place):', *rows_for, sep='\n    ')
    z = np.argsort(-np.abs(R + l))[:10]; print('  groups (reads, candidates, difference by reads, by length, mean fit true, true, called, called, expected true, called):'); [print('   ', int(N[x]), int((u.BIN[g.row[idx[gr == x][0], :-1]] == 1).sum()) if N[x] else '-', round(R[x], 1), round(l[x], 1), *(round(float(m[y][x]), 2) for y in (i, j, *c)), round(o['lam'] * (E[x, i] + E[x, j]), 1), round(o['lam'] * (E[x, c[0]] + E[x, c[1]]), 1)) for x in z]
    print('  sum over the groups that favour the called pair', round((R + l)[R + l > 0].sum(), 1), 'the true pair', round((R + l)[R + l < 0].sum(), 1))
