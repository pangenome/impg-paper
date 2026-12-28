#!/usr/bin/env python3
"""Genotypes from two inputs of the same region together, the graph and the SYNG index of impg.
1. Candidates = sequences of the graph, each with the SYNG candidate that overlaps it most (without one: lowest score).
2. Reads of one copy, for every person and region: mean over the features that every candidate holds once, without the lowest and the highest tenth, / 2. Nodes and edges of SYNG apart, edges of a graph take that of the nodes. Under 20 such features: median of the person over the regions.
3. Local depth of a SYNG feature: (reads + 5) / (expected reads + 5) on the features of the same type that 80% of the candidates hold, within 300 bases on the walks. In a repeat = over half of the syncmers within 300 bases are held more than once by some candidate.
4. Log likelihood of a pair for a feature with x reads: x ln(mu) - (x + r) ln(1 + mu / r), mu = reads of one copy x local depth x (k x copies + eps), at most cap under the best number of copies, times sqrt(ln(candidates / candidates with the feature)). The multiple k that fits a term best counts.
5. Score of a pair = sum over the terms of the rule (rules.py). Term cosine: -ln(1 - cosine^2) with the cosine of impg.
6. Decision: probability of a pair ~ exp(score / T), call = the pair with the highest expected closeness to the true pair, closeness of two sequences = 1 / (1 + e / 10^-3.3), e = bases of the graph that differ / bases. Equal pairs: score, then names as impg on a graph.
It reads feat/INPUT/TEST/REGION.npz and walks/TEST/REGION.npz (walks.py), never the truth.
Usage: two.py TEST RULE PROCESSES OUT.tsv.gz [shift|none]   shift = every person gets the reads of the next one, none = no reads (controls)"""
import os, sys
os.environ['OMP_NUM_THREADS'] = os.environ['OPENBLAS_NUM_THREADS'] = '1'
import glob, gzip, resource, time
from concurrent.futures import ProcessPoolExecutor
from common import *
from core import _ll, around
from rules import RULES
T, RULE, N, OUT = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]; CONTROL = sys.argv[5] if len(sys.argv) > 5 else ''; R = RULES[RULE]; USED = list(dict.fromkeys(t[1] for t in R['terms'])); GRAPH = next((i for i in USED if i != 'syng'), 'impgd')
def features(i, r):
    z = np.load(f'{G}/feat/{i}/{T}/{r}.npz'); X = z['X'].astype(float); X = np.roll(X, -1, 0) if CONTROL == 'shift' else X * 0 if CONTROL == 'none' else X; return NS(i=i, names=[str(n) for n in z['names']], people=[str(p) for p in z['samples']], M=z['M'].astype(np.int64), X=X, node=z['isnode'], kept=z['kept'], bases=z['length'].astype(float), order=z['graph_order'] if i != 'syng' else None)
def one_copy(r):   # {input: people, reads of one copy on nodes and on edges, nan with under 20 features}
    o = {}
    for i in USED:
        f = features(i, r); core = f.kept & (f.M.min(0) == 1) & (f.M.max(0) == 1); v = []
        for b in (f.node, ~f.node): x = np.sort(f.X[:, core & b], 1); n = x.shape[1]; v.append(x[:, n // 10:n - n // 10].mean(1) / 2 if n >= 20 else np.full(len(x), np.nan))
        o[i] = f.people, *(v if i == 'syng' else (v[0], v[0]))
    return o
def likelihood(f, sel, lam, near, o, a, b):   # people x pairs, a and b = rows of the two candidates of every pair
    q = np.flatnonzero(sel & (f.M.min(0) != f.M.max(0)))
    if len(q) == 0: return np.zeros((len(f.X), 1))
    M = f.M[:, q]; w = np.sqrt(np.log(len(M) / (M > 0).sum(0))); c, inv = np.unique(M, axis=1, return_inverse=True); s = np.argsort(c.max(0) > 1, kind='stable'); c = c[:, s]; back = np.argsort(s); inv = back[inv.ravel()]; n0 = int((c.max(0) <= 1).sum()); fo = np.argsort(inv, kind='stable')
    v, gp, gi = [np.arange(3)], [0, 3], np.zeros((c.shape[1] - n0, len(a)), np.uint16)   # copies that the pairs have, for the features that a candidate holds more than once
    for x in range(len(gi)): u, y = np.unique(c[a, n0 + x] + c[b, n0 + x], return_inverse=True); v.append(u); gp.append(gp[-1] + len(u)); gi[x] = y.ravel()
    B = np.ascontiguousarray(c[:, :n0].astype(float)); l = np.where(f.node[q], lam[0][:, None], lam[1][:, None]) * (near[:, q] if near is not None else 1.)
    return _ll(f.X[:, q].copy(), np.ascontiguousarray(l), np.ascontiguousarray(np.broadcast_to(w, l.shape)), fo, np.searchsorted(inv[fo], np.arange(c.shape[1] + 1)), B, np.ascontiguousarray(B.T), np.concatenate(v).astype(float), np.array(gp), gi, a, b, np.array(o.get('free', (1.,)), float), o['eps'], float(o['r']), float(o['cap']), float(o['cap']), False)
def cosine(f, a, b):
    M, X = f.M[:, f.kept].astype(float), f.X[:, f.kept]; w = np.log(len(M) / np.maximum((M > 0).sum(0), 1)) * M.any(0); w = np.where((X * w).any(1)[:, None], w, 1.); A = (w * X) @ M.T; W1 = w[0] if (w == w[0]).all() else None; K = (M * W1) @ M.T if W1 is not None else np.stack([(M * v) @ M.T for v in w]); k = np.einsum('...ii->...i', K); n = k[..., a] + k[..., b] + 2 * K[..., a, b]; s = (w * X * X).sum(1)[:, None]; q = np.sqrt(np.maximum(n, 0) * s)
    c = np.divide(A[:, a] + A[:, b], q, out=np.zeros((len(X), len(a))), where=q > 1e-9); return -np.log(np.maximum(1 - np.minimum(c, 1) ** 2, 1e-9))
def region(job):
    r, D, med = job; t0 = time.time(); F = {i: features(i, r) for i in dict.fromkeys([GRAPH, *USED])}; g = F[GRAPH]; people = g.people; i, j = np.triu_indices(len(g.names)); row = {GRAPH: np.arange(len(g.names))}; none = np.zeros(len(i), bool); S = np.zeros((len(people), len(i)))
    if 'syng' in USED: u = unify(g.names, F['syng'].names); row['syng'] = np.where(u < 0, 0, u); none = (u[i] < 0) | (u[j] < 0)
    lam, near, rep = {}, {}, None
    for x in USED:
        f = F[x]; at = [f.people.index(p) for p in people]; f.X = f.X[at]; who, n, e = D[x]; m = np.array([med[x, p] for p in people]); lam[x] = [np.maximum(np.where(np.isnan(v[at]), m[:, q], v[at]), .1 * m[:, q]) for q, v in enumerate((n, e))]; near[x] = None
    if any(x == 'syng' and k != 'cosine' for _, x, k, _ in R['terms']):
        f = F['syng']; z = np.load(f'{W}/walks/{"cmrg-hprc" if T in DEP else T}/{r}.npz'); shared = f.kept & ((f.M > 0).sum(0) >= .8 * len(f.M)); v = np.flatnonzero(f.M.min(0) != f.M.max(0)); var = np.full(f.M.shape[1], -1); var[v] = np.arange(len(v)); near['syng'] = np.ones(f.X.shape); rep = np.zeros(f.M.shape[1], bool)
        if len(v): O, E, share = around(z['ptr'], z['node'], z['edge'], z['pos'] + 31.5, var, shared, f.M.max(0) > 1, 2 * f.M.mean(0), f.X, 300.); E = E * np.where(f.node[v], lam['syng'][0][:, None], lam['syng'][1][:, None]); near['syng'][:, v] = np.clip((O + 5) / (E + 5), .02, 3); rep[v] = share > .5
    for b, x, kind, o in R['terms']:
        f = F[x]; a1, a2 = row[x][i], row[x][j]; sel = ~f.kept if kind == 'masked' else f.kept & ~rep if kind == 'unique' else f.kept & rep if kind == 'repeat' else f.kept; s = np.broadcast_to(cosine(f, a1, a2) if kind == 'cosine' else likelihood(f, sel, lam[x], near[x], o, a1, a2), S.shape).copy()
        if x == 'syng' and none.any(): s[:, none] = s[:, ~none].min(1, keepdims=True)
        S += b * s
    A = S
    if R['T']:
        c = F[R['close']] if R['close'] in F else features(R['close'], r); y = row[R['close']]; B = (c.M[:, c.node] * (c.bases[c.node] if c.i != 'syng' else 28.)).astype('f4')[y]; n = B.sum(1); e = (np.array([np.abs(B - b).sum(1) for b in B]) + np.abs(n[:, None] - n)) / 2 / np.maximum(n[:, None], n); c = (1 / (1 + e / (R.get('e0', 1) * 10 ** -3.3))).astype('f4')
        C = np.maximum(c[i][:, i] + c[j][:, j], c[i][:, j] + c[j][:, i]); p = np.exp((S - S.max(1, keepdims=True)) / R['T']); p /= p.sum(1, keepdims=True); e = p.astype('f4') @ C; A = np.where(e >= e.max(1, keepdims=True) - 1e-5, S, -np.inf)
    top = A.max(1, keepdims=True); p = np.where(A >= top - TIE, tie_rank(g.names, g.order), 1 << 60).argmin(1); own = S[:, i == j]; o = []
    for q, s in enumerate(people): a, b = i[p[q]], j[p[q]]; a, b = (a, b) if own[q, a] >= own[q, b] else (b, a); o.append((T, s, r, g.names[a], g.names[b], f'{S[q, p[q]]:.6f}'))
    return o, int(((A >= top - TIE).sum(1) > 1).sum()), int((p != np.where(S >= S.max(1, keepdims=True) - TIE, tie_rank(g.names, g.order), 1 << 60).argmin(1)).sum()), int(none[i == j].sum()), len(g.names), time.time() - t0
if __name__ == '__main__':
    rs = sorted({os.path.basename(f)[:-4] for f in glob.glob(f'{G}/feat/{GRAPH}/{T}/*.npz')}, key=lambda r: int(r.split('_')[1]) - int(r.split('_')[2])); t0 = time.time(); log(f'start: {T}, {len(rs)} regions, rule {RULE} {R}, control {CONTROL or "no"}, {N} processes')
    with ProcessPoolExecutor(N) as ex:
        D = dict(zip(rs, ex.map(one_copy, rs))); V = {}
        for x in D.values():
            for i, (who, n, e) in x.items(): [V.setdefault((i, p), []).append((n[q], e[q])) for q, p in enumerate(who)]
        med = {k: np.nanmedian(np.array(v), 0) for k, v in V.items()}; log(f'reads of one copy: median over the people {({i: np.round(np.median([v for (a, _), v in med.items() if a == i], 0), 3).tolist() for i in USED})}, regions with under 20 features {({i: [sum(bool(np.isnan(x[i][k]).all()) for x in D.values()) for k in (1, 2)] for i in USED})}, {time.time() - t0:.0f} s')
        O = list(ex.map(region, [(r, D[r], med) for r in rs]))
    rows = sorted(x for o in O for x in o[0])
    with gzip.open(OUT, 'wt') as f: print('test', 'sample', 'region', 'name_1', 'name_2', 'score', sep='\t', file=f); [print(*x, sep='\t', file=f) for x in rows]
    log(f'end: {len(rows)} calls in {OUT}, {sum(o[1] for o in O)} person-regions with more than one best pair, the decision changed the pair in {sum(o[2] for o in O)}, {sum(o[3] for o in O)} of {sum(o[4] for o in O)} candidates without a SYNG candidate, {sum(o[5] for o in O):.0f} s of processor, {time.time() - t0:.0f} s in all, largest process {max(resource.getrusage(w).ru_maxrss for w in (resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN)) / 1024:.0f} MB')
