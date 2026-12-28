"""Runs variants of the rule on the tune regions. A variant is a function (R, t) -> call of every person (index of the pair). report() prints right haplotypes at 1X, 2X, 5X, 30X, the change against impg today, and the person-regions repaired (more right haplotypes) and spoiled (fewer)."""
import collections, sys, time, numpy as np, numba as nb
from concurrent.futures import ProcessPoolExecutor
import ties as k
@nb.njit(cache=True)
def pairsum(U, off, T, I, J):   # sum over the features of T[person, off[u] + copies of the pair]
    P = T.shape[0]; o = np.zeros((P, len(I))); at = np.empty(U.shape[1], np.int64)
    for q in range(len(I)):
        a, b = I[q], J[q]
        for u in range(U.shape[1]): at[u] = off[u] + U[a, u] + U[b, u]
        for p in range(P):
            s = 0.
            for u in range(U.shape[1]): s += T[p, at[u]]
            o[p, q] = s
    return o
class Tab:   # features with the same copies in every candidate are added together
    def __init__(s, R, f):
        s.R = R; s.f = f; M = R.M[:, f].astype('i8'); U, inv = np.unique(M, axis=1, return_inverse=True); s.U = np.ascontiguousarray(U); s.inv = inv.ravel(); s.mx = 2 * U.max(0) if U.shape[1] else np.zeros(0, 'i8'); s.off = np.r_[0, np.cumsum(s.mx + 1)][:-1].astype('i8'); s.n = int((s.mx + 1).sum()); s.f_mx = s.mx[s.inv]; s.f_off = s.off[s.inv]
        s.rep = np.repeat(np.arange(len(f)), s.f_mx + 1); s.c = np.arange(len(s.rep)) - np.repeat(np.r_[0, np.cumsum(s.f_mx + 1)][:-1], s.f_mx + 1); s.to = s.f_off[s.rep] + s.c   # one row per feature and number of copies
    def __call__(s, fun):   # fun(rows of features (positions in f), copies) -> people x rows
        v = fun(s.rep, s.c); T = np.zeros((len(v), s.n)); [np.add.at(T[p], s.to, v[p]) for p in range(len(v))]; return pairsum(s.U, s.off, T, s.R.i, s.R.j)
def depth(R, t):   # bases on one haplotype per base, from the used nodes that every candidate holds once
    f = np.flatnonzero(R.isnode & R.kept & (R.M.min(0) == 1) & (R.M.max(0) == 1)); L = R.length[f]
    if L.sum() < 500: f = np.flatnonzero(R.isnode & (R.M.min(0) == 1) & (R.M.max(0) == 1)); L = R.length[f]
    d = R.X[t][:, f] @ L / max(L.sum(), 1) / 2 if len(f) else R.X[t][:, R.isnode] @ R.length[R.isnode] / (R.M[:, R.isnode] @ R.length[R.isnode]).mean() / 2; return np.maximum(d, 1e-3)
@nb.njit(cache=True, fastmath=True)
def patsum(V, off, T, I, J):   # the same, V = features x candidates, T = people x rows, features outside
    P = T.shape[0]; n = len(I); o = np.zeros((P, n), np.float32); at = np.empty(n, np.int64)
    for u in range(V.shape[0]):
        for q in range(n): at[q] = off[u] + V[u, I[q]] + V[u, J[q]]
        for p in range(P):
            a = o[p]; b = T[p]
            for q in range(n): a[q] += b[at[q]]
    return o
def lex(R, t, first, second, eps=k.EPS):   # highest first score, then highest second score among the pairs within eps, then the order of impg
    g = first >= first.max(1, keepdims=True) - eps; x = np.where(g, second, -np.inf); return R.pick(x, R.prior(t), 1e-9 * np.maximum(1, np.abs(x.max(1, keepdims=True))))
def run(VAR, inputs, procs, which='tune', out=False):   # out: people without their own sequences in the panel
    P = k.part(which); t0 = time.time()
    with ProcessPoolExecutor(procs) as ex: rows = [x for v in ex.map(work, [(i, r, VAR.__module__, VAR.__name__, out) for i in inputs for r in P]) for x in v]
    print(f'{which}: {len(P)} regions, {time.time() - t0:.1f} s', flush=True); return rows
def work(a):
    inp, r, mod, name, out = a; import importlib; m = sys.modules.get(mod) or importlib.import_module(mod); R = k.Region(inp, r, out=out); o = []; best = np.where(R.ok, np.where(R.allow, np.maximum(R.hiA, R.hiB), 0).max(1) if out else np.maximum(R.hiA, R.hiB).max(1), 0).sum()
    for t in k.TESTS:
        old = R.high(t, R.pick(R.base(t)[0], R.prior(t)))
        o.append((inp, 'best pair of the panel', t, r, int(best), 0, 0, int(old[R.ok].sum())))
        for n, c in getattr(m, name)(R, t): new = R.high(t, c); g = R.ok; o.append((inp, n, t, r, int(new[g].sum()), int((new[g] > old[g]).sum()), int((new[g] < old[g]).sum()), int(old[g].sum())))
    return o
def report(rows, out=None):
    I = list(dict.fromkeys(x[0] for x in rows)); L = ['input\tvariant\t1X\t2X\t5X\t30X\tgain 1X\tgain 2X\tgain 5X\tgain 30X\trep/spo 1X\trep/spo 2X\trep/spo 5X\trep/spo 30X']; D = collections.defaultdict(lambda: np.zeros(4, int))
    for x in rows: D[x[0], x[1], x[2]] += x[4:8]
    for i in I:
        for n in ('impg today', *dict.fromkeys(x[1] for x in rows if x[0] == i)):
            q = [D[i, n, t] for t in k.TESTS] if n != 'impg today' else [D[next(z for z in D if z[0] == i and z[2] == t)] * [0, 0, 0, 1] + [0, 0, 0, 0] for t in k.TESTS]
            if n == 'impg today': q = [np.array([y[3], 0, 0, y[3]]) for y in q]
            L.append('\t'.join(map(str, (i, n, *(y[0] for y in q), *(f'{y[0] - y[3]:+d}' for y in q), *(f'{y[1]}/{y[2]}' for y in q)))))
    print('\n'.join(L), flush=True)
    if out: open(out, 'w').write('\n'.join(L) + '\n')
