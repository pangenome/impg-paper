#!/usr/bin/env python3
"""Fast evaluation of pair scores for the study "impg genotype above 2X", idea depth.
  load(inp, test, region)   one region: candidates, features, coverage of all people, all pairs in the order of the ties, right haplotypes (QV > 33) of every pair and person
  base(R)                   cosine of impg for every person and pair, and the values that decide a tie
  pick(S, tol, tie)         index of the first pair of every person
  run(inp, tests, fn, ...)  fn(R) = {rule: index of the pair of every person} over all regions in parallel, returns the calls
Usage: ev.py check INPUT PROCESSES TEST...   the present impg from the features against the stored counts"""
import collections, os, sys, time, numpy as np
from types import SimpleNamespace
from concurrent.futures import ProcessPoolExecutor
os.environ.setdefault('OMP_NUM_THREADS', '1')
G = '/moosefs/guarracino/impg-paper/genotype-above-2x'; D = f'{G}/ideas/depth'; sys.path.insert(0, f'{G}/scripts'); import harness
CMRG = ('cmrg-1X', 'cmrg-2X', 'cmrg-5X', 'cmrg-hprc'); LAB = {'cmrg-1X': '1X', 'cmrg-2X': '2X', 'cmrg-5X': '5X', 'cmrg-hprc': '30X'}
def log(m): print(f"[{time.strftime('%FT%T%z')}] {m}", file=sys.stderr, flush=True)
def load(inp, test, region, feats=True):
    z = np.load(f'{G}/feat/{inp}/{test}/{region}.npz'); T = harness.truth(test); R = SimpleNamespace(inp=inp, test=test, region=region, names=[str(n) for n in z['names']]); K = len(R.names)
    S = [str(s) for s in z['samples']]; keep = [i for i, s in enumerate(S) if (s, region) in T]; R.samples = [S[i] for i in keep]
    if feats:
        R.M = z['M']; R.X = z['X'][keep].astype(float); R.kept = z['kept']; R.isnode = z['isnode']; R.length = z['length']; R.keys = z['keys']
    I, J = np.triu_indices(K)
    if inp == 'syng':
        R.anchors = z['anchors']; path = np.array([n.rsplit(':', 1)[0] for n in R.names]); start = [int(n.rsplit(':', 1)[1].split('-')[0]) for n in R.names]; ok = (I == J) | (path[I] != path[J]); I, J = I[ok], J[ok]   # two copies of one sequence are no pair
        R.own = np.array(sorted(range(K), key=lambda c: (-R.anchors[c], path[c], start[c])))   # order of the candidates with the same cosine
    else:
        o = z['graph_order']; key = ['$'.join((R.names[i], R.names[j]) if o[i] <= o[j] else (R.names[j], R.names[i])) for i, j in zip(I, J)]; q = np.array(sorted(range(len(key)), key=key.__getitem__)); I, J = I[q], J[q]   # ties by the text NAME1$NAME2
    R.I, R.J = I, J; m = harness.mat(harness.SET[test], region); ix = [m.ix(n) for n in R.names]; R.noqv = np.array([x is None for x in ix]); q = m.q[[x or 0 for x in ix]].astype(float); q[R.noqv] = 0
    R.good = np.zeros((len(R.samples), len(I)), 'i1'); R.len = np.array([abs(int(n.split('(')[0].rsplit(':', 1)[1].split('-')[1]) - int(n.split('(')[0].rsplit(':', 1)[1].split('-')[0])) for n in R.names])
    R.truth = [tuple(m.t[x] for x in T[s, region]) for s in R.samples]
    for s, (a, b) in enumerate(R.truth):
        d = q[I, a] + q[J, b] >= q[I, b] + q[J, a]; R.good[s] = np.where(d, (q[I, a] > 33).astype('i1') + (q[J, b] > 33), (q[I, b] > 33).astype('i1') + (q[J, a] > 33))
    R.q = q; return R
def cosine(M, X, w, I, J):   # cosine of impg for people x pairs, dot products and own cosine of every candidate
    d = (X * w) @ M.T; g = (M * w) @ M.T; q = np.diag(g); n = np.sqrt(np.maximum(q[I] + q[J] + 2 * g[I, J], 0)); s = np.sqrt((X * X * w).sum(1)); t = d[:, I] + d[:, J]
    with np.errstate(divide='ignore', invalid='ignore'): c = np.where((n > 0) & (s[:, None] > 0), t / (n * s[:, None]), 0); o = np.where((q > 0) & (s[:, None] > 0), d / (np.sqrt(q) * s[:, None]), 0)
    return c, t, o
def weights(M): n = (M > 0).sum(0); return np.where(n > 0, np.log(len(M) / np.maximum(n, 1)), 0)
def base(R):
    k = R.kept; M = R.M[:, k].astype(float); X = R.X[:, k]; w = weights(M); C, T, O = cosine(M, X, w, R.I, R.J); z = ~(X * w).any(1)   # nobody on a weighted feature: weights 1
    if z.any(): c, t, o = cosine(M, X[z], np.ones(len(w)), R.I, R.J); C[z], T[z], O[z] = c, t, o
    return C, T, O
def order(R, O, T):   # tie order of SYNG for every person: larger dot product, then the candidates by their own cosine
    if R.inp != 'syng': return None
    r = np.empty_like(O, int)
    for s in range(len(O)): r[s, R.own[np.argsort(-O[s][R.own], kind='stable')]] = np.arange(O.shape[1])
    a = np.minimum(r[:, R.I], r[:, R.J]); b = np.maximum(r[:, R.I], r[:, R.J]); return T, a * O.shape[1] + b
def pick(S, tol=1e-10, tie=None):
    m = S.max(1, keepdims=True); t = S >= m - tol
    if tie is None: return t.argmax(1)
    o = np.empty(len(S), int)
    for s in range(len(S)): i = np.flatnonzero(t[s]); o[s] = i[np.lexsort((tie[1][s][i], -np.round(tie[0][s][i], 9)))[0]]
    return o
def _one(a):
    fn, inp, t, r, kw = a; R = load(inp, t, r); o = fn(R, **kw); return t, r, R.samples, {k: (v, R.good[np.arange(len(v)), v], R.I[v], R.J[v]) for k, v in o.items()}
def run(inp, tests, fn, procs, part='tune', regions=None, **kw):
    P = harness.part(tests[0]); J = [(fn, inp, t, r, kw) for t in tests for r in harness.regions(t) if (part == 'all' or P[r] == part) and (regions is None or r in regions)]; J.sort(key=lambda a: int(a[3].split('_')[1]) - int(a[3].split('_')[2]))
    with ProcessPoolExecutor(procs) as ex: return list(ex.map(_one, J, chunksize=1))
def table(res, names=None):   # rule: right haplotypes per test
    c = collections.defaultdict(collections.Counter); n = collections.Counter()
    for t, r, S, o in res:
        n[t] += 2 * len(S)
        for k, v in o.items(): c[k][t] += int(v[1].sum())
    return c, n
def compare(res, a, b):   # sample-regions repaired and spoiled by rule b against rule a
    c = collections.defaultdict(lambda: [0, 0, 0])
    for t, r, S, o in res: d = o[b][1].astype(int) - o[a][1]; c[t][0] += int((d > 0).sum()); c[t][1] += int((d < 0).sum()); c[t][2] += int((o[b][0] != o[a][0]).sum())
    return c
def _base(R): C, T, O = base(R); return {'impg': pick(C, 1e-10, order(R, O, T))}
if __name__ == '__main__':
    inp, n, tests = sys.argv[2], int(sys.argv[3]), sys.argv[4:]; prog = {'impgd': 'fastga', 'impgw': 'wfmash', 'syng': 'syng'}[inp]; log(f'start {inp} {tests}, {n} processes')
    print('input', 'test', 'part', 'haplotypes', 'high_stored', 'high_rebuilt', 'same_pair', sep='\t')
    for t in tests:
        res = run(inp, [t], _base, n, 'all'); P = harness.part(t); st = harness.stored(t)[prog]; m = {}; N = {r: [str(x) for x in np.load(f'{G}/feat/{inp}/{t}/{r}.npz')['names']] for r in P}
        for _, r, S, o in res:
            for s, i, j, g in zip(S, o['impg'][2], o['impg'][3], o['impg'][1]): m[s, r] = (N[r][i], N[r][j], g)
        for p in ('tune', 'hold', 'all'):
            K = [k for k in m if p in ('all', P[k[1]])]; row = lambda k, v: sorted(-1 if x is None else x for x in (harness.mat(harness.SET[t], k[1]).ix(x) for x in v[:2])); same = sum(row(k, m[k]) == row(k, st[k]) if st[k] else 0 for k in K)
            print(inp, t, p, 2 * len(K), sum(sum(x > 33 for x in st[k][2:]) if st[k] else 0 for k in K), sum(int(m[k][2]) for k in K), same, sep='\t', flush=True)
    log('end')
