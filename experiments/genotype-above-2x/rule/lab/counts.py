"""Log likelihood of the reads on the syncmers and on their edges, for all pairs of SYNG candidates (idea two-inputs, rule one.syng), on the candidates of the SYNG index alone and with one depth per region."""
import numpy as np, units as u
from twocore import _ll, around
W = f'{u.h.G}/ideas/two-inputs/walks'; FREE = (.45, .65, .85, 1., 1.25); LOW = (.1, .2, .3) + FREE
def lam(M, X, node, kept):   # reads of one copy of a person on nodes and on edges
    core = kept & (M.min(0) == 1) & (M.max(0) == 1); o = []
    for b in (node, ~node):
        x = np.sort(X[:, core & b], 1); n = x.shape[1]
        o.append(x[:, n // 10:n - n // 10].mean(1) / 2 if n >= 20 else X[:, b & kept].sum(1) / max(2 * M[:, b & kept].sum(1).mean(), 1))
    return [np.maximum(v, 1e-3) for v in o]
def like(M, X, node, sel, lm, near, a, b, eps, r, cap, free, capg=np.inf):   # people x pairs
    q = np.flatnonzero(sel & (M.min(0) != M.max(0)))
    if len(q) == 0: return np.zeros((len(X), len(a)))
    m = M[:, q]; w = np.sqrt(np.log(len(m) / (m > 0).sum(0))); c, inv = np.unique(m, axis=1, return_inverse=True); s = np.argsort(c.max(0) > 1, kind='stable'); c = c[:, s]; back = np.argsort(s); inv = back[inv.ravel()]; n0 = int((c.max(0) <= 1).sum()); fo = np.argsort(inv, kind='stable')
    v, gp, gi = [np.arange(3)], [0, 3], np.zeros((c.shape[1] - n0, len(a)), np.uint16)
    for x in range(len(gi)): z, y = np.unique(c[a, n0 + x] + c[b, n0 + x], return_inverse=True); v.append(z); gp.append(gp[-1] + len(z)); gi[x] = y.ravel()
    B = np.ascontiguousarray(c[:, :n0].astype(float)); l = np.where(node[q], lm[0][:, None], lm[1][:, None]) * near[:, q]
    return _ll(X[:, q].copy(), np.ascontiguousarray(l), np.ascontiguousarray(np.broadcast_to(w, l.shape)), fo, np.searchsorted(inv[fo], np.arange(c.shape[1] + 1)), B, np.ascontiguousarray(B.T), np.concatenate(v).astype(float), np.array(gp), gi, a, b, np.array(free, float), eps, float(r), float(cap), float(cap), False, float(capg))
def syng(z, walk, local=True, **k):   # z = feature file, walk = positions; people x pairs (upper triangle)
    M, X, node, kept = z['M'].astype(np.int64), z['X'].astype(float), z['isnode'], z['kept']; a, b = np.triu_indices(len(M)); lm = lam(M, X, node, kept); near = np.ones(X.shape); rep = np.zeros(M.shape[1], bool)
    shared = kept & ((M > 0).sum(0) >= .8 * len(M)); v = np.flatnonzero(M.min(0) != M.max(0)); var = np.full(M.shape[1], -1); var[v] = np.arange(len(v))
    if len(v) and local: O, E, share = around(walk['ptr'], walk['node'], walk['edge'], walk['pos'] + 31.5, var, shared, M.max(0) > 1, 2 * M.mean(0), X, 300.); E = E * np.where(node[v], lm[0][:, None], lm[1][:, None]); near[:, v] = np.clip((O + 5) / (E + 5), .02, 3); rep[v] = share > .5
    p = dict(eps=.001, r=15, cap=8) | k; return like(M, X, node, kept & ~rep, lm, near, a, b, free=FREE, **p) + like(M, X, node, kept & rep, lm, near, a, b, free=LOW, **p)
