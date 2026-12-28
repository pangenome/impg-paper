"""Score of impg on the SYNG path, rebuilt from feat/syng/TEST/REGION.npz with the same order of the sums and of the ties (src/genotyping.rs and src/commands/genotype.rs of impg 5fac78a), so equal doubles.
  Z = load(TEST, REGION)             the arrays of the file, features outside of the mask left out
  a, b, sim, dot = rank(Z, person)   every pair from the first to the last, a and b = rows of Z.names, None = no call"""
import math, numpy as np, numba as nb
from types import SimpleNamespace
FT = '/moosefs/guarracino/impg-paper/genotype-above-2x/feat/syng'
def load(test, region):
    z = np.load(f'{FT}/{test}/{region}.npz'); k = z['kept']; Z = SimpleNamespace(names=[str(n) for n in z['names']], anchors=z['anchors'], samples=[str(s) for s in z['samples']], M=z['M'][:, k].astype(float), X=z['X'][:, k].astype(float))
    H = len(Z.names); car = (Z.M > 0).sum(0); Z.w = np.array([math.sqrt(math.log(H / n)) if n else 0. for n in car]); Z.path = [n.rsplit(':', 1)[0] for n in Z.names]; Z.start = [int(n.rsplit(':', 1)[1].split('-')[0]) for n in Z.names]
    Z.ptr = np.concatenate([[0], np.cumsum((Z.M > 0).sum(1))]); Z.idx = np.nonzero(Z.M)[1]; return Z   # features of every candidate, by feature
@nb.njit(cache=True)
def norm(x):
    t = 0.
    for v in x: t += v * v
    return math.sqrt(t)
@nb.njit(cache=True)
def single(A, x, ptr, idx, nx):
    o = np.zeros(len(ptr) - 1)
    for c in range(len(o)):
        d = g2 = 0.
        for p in range(ptr[c], ptr[c + 1]): g = A[c, idx[p]]; g2 += g * g; d += g * x[idx[p]]
        if nx > 0 and g2 > 0: o[c] = d / (nx * math.sqrt(g2))
    return o
@nb.njit(cache=True)
def pairs(A, x, ptr, idx, order, nx):
    K = len(order); n = K * (K + 1) // 2; a = np.empty(n, np.int64); b = np.empty(n, np.int64); sim = np.zeros(n); dot = np.zeros(n); q = 0
    for u in range(K):
        i = order[u]
        for v in range(u, K):
            j = order[v]; d = g2 = 0.
            for p in range(ptr[i], ptr[i + 1]): f = idx[p]; g = A[i, f] + A[j, f]; g2 += g * g; d += g * x[f]
            for p in range(ptr[j], ptr[j + 1]):
                f = idx[p]
                if A[i, f] == 0: g = A[j, f]; g2 += g * g; d += g * x[f]
            a[q] = i; b[q] = j; dot[q] = d
            if nx > 0 and g2 > 0: sim[q] = d / (nx * math.sqrt(g2))
            q += 1
    return a, b, sim, dot
def rank(Z, person, top_k=200):
    v = Z.X[Z.samples.index(person)]; w = Z.w
    if not (v * w).any(): w = np.ones(len(v))   # no read on a feature with weight: impg takes the cosine without weights
    A, x = Z.M * w, v * w; s = single(A, x, Z.ptr, Z.idx, norm(x)); o = np.array(sorted(range(len(s)), key=lambda c: (-s[c], -Z.anchors[c], Z.path[c], Z.start[c])))[:top_k or None]
    nx = norm(x[(Z.M[o] > 0).any(0)])
    if nx == 0: return None
    a, b, sim, dot = pairs(A, x, Z.ptr, Z.idx, o, nx); q = np.lexsort((-dot, -sim)); p = np.array(Z.path); q = q[(a[q] == b[q]) | (p[a[q]] != p[b[q]])]   # two copies of one sequence are no pair
    return a[q], b[q], sim[q], dot[q]
