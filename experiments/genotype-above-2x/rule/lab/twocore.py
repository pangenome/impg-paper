"""Compiled parts of two.py and like.py
  _ll       people x pairs, log likelihood of the reads (see like.py)
  around    for every feature the reads and the copies of the shared features within B bases on the walks, and the share of repeated nodes there"""
import math, numba as nb, numpy as np
@nb.njit(cache=True, error_model='numpy')
def _ll(X, l, w, fo, fp, B, BT, gv, gp, gi, I, J, ks, eps, r, capx, capm, nb1, capg=np.inf):   # l = reads expected of one copy, r = 0 Poisson, capg = most that all features with the same copies on every candidate can take together
    n, C, C0, K = len(X), len(fp) - 1, B.shape[1], len(I); out = np.full((n, K), -np.inf); most = int((gp[1:] - gp[:-1]).max()); T = np.zeros(most); v = np.zeros(most); m = np.zeros(most); a1 = np.zeros(C0); b2 = np.zeros(C0); S = np.zeros(K); BB = np.zeros(B.shape)
    for p in range(n):
        for k in ks:
            S[:] = 0; t0 = 0.
            for c in range(C):
                z = 0 if c < C0 else c - C0 + 1; a, b = gp[z], gp[z + 1]; T[:b - a] = 0
                for h in range(fp[c], fp[c + 1]):
                    f = fo[h]; x = X[p, f]; e = l[p, f]; best = -np.inf
                    for y in range(b - a):
                        g = k * gv[a + y] + eps; m[y] = e * g
                        if nb1: s = r * g; v[y] = math.lgamma(x + s) - math.lgamma(s) - s * math.log1p(e / r) + x * math.log(e / (r + e))
                        elif r > 0: v[y] = (x * math.log(m[y]) if x > 0 else 0.) - (x + r) * math.log1p(m[y] / r)
                        else: v[y] = (x * math.log(m[y]) if x > 0 else 0.) - m[y]
                        if v[y] > best: best = v[y]
                    t0 += w[p, f] * best   # so that the multiples of the depth can be compared
                    for y in range(b - a): T[y] -= w[p, f] * min(best - v[y], capx if m[y] < x else capm)
                top = T[:b - a].max()
                for y in range(b - a): T[y] = max(T[y], top - capg)
                if c < C0: t0 += T[0]; a1[c] = T[1] - T[0]; b2[c] = T[2] - 2 * T[1] + T[0]
                else:
                    g_ = gi[c - C0]
                    for q in range(K): S[q] += T[g_[q]]
            for q in range(K): S[q] += t0
            if C0:
                u = np.dot(B, a1)
                for i in range(len(B)):
                    for c in range(C0): BB[i, c] = B[i, c] * b2[c]
                Q = np.dot(BB, BT)
                for q in range(K): S[q] += u[I[q]] + u[J[q]] + Q[I[q], J[q]]
            for q in range(K):
                if S[q] > out[p, q]: out[p, q] = S[q]
    return out
@nb.njit(cache=True)
def around(ptr, node, edge, mid, var, shared, many, copies, X, B):   # node, edge = features on the walks (edge i lies between node i and i + 1), var = row of the feature in the output or -1
    n, V = len(X), int(var.max()) + 1; O = np.zeros((n, V)); E = np.zeros(V); rep = np.zeros(V); occ = np.zeros(V)
    for w in range(len(ptr) - 1):
        a, b = ptr[w], ptr[w + 1]; L = b - a; cr = np.zeros(L + 1)
        for q in range(L): cr[q + 1] = cr[q] + many[node[a + q]]
        for kind in range(2):
            f = node[a:b] if kind == 0 else edge[a:b - 1]; K = len(f)
            if K <= 0: continue
            m = mid[a:b].copy() if kind == 0 else (mid[a:b - 1] + mid[a + 1:b]) / 2; ce = np.zeros(K + 1); cx = np.zeros((K + 1, n))
            for q in range(K):
                ce[q + 1] = ce[q] + (copies[f[q]] if shared[f[q]] else 0.)
                for p in range(n): cx[q + 1, p] = cx[q, p] + (X[p, f[q]] if shared[f[q]] else 0.)
            for q in range(K):
                v = var[f[q]]
                if v < 0: continue
                lo, hi = np.searchsorted(m, m[q] - B), np.searchsorted(m, m[q] + B, side='right'); r0, r1 = np.searchsorted(mid[a:b], m[q] - B), np.searchsorted(mid[a:b], m[q] + B, side='right'); occ[v] += 1; E[v] += ce[hi] - ce[lo]; rep[v] += (cr[r1] - cr[r0]) / (r1 - r0) if r1 > r0 else 0.
                for p in range(n): O[p, v] += cx[hi, p] - cx[lo, p]
    return O / np.maximum(occ, 1), E / np.maximum(occ, 1), rep / np.maximum(occ, 1)
