#!/usr/bin/env python3
"""impg genotype with a likelihood of the reads and of the read depth (study "impg genotype above 2X", idea depth). Makes the calls of one test, never opens the truth or the quality values.
Rule points: every fragment (two mates, or one when the other has no alignment) is a point on the pair (i, j) of candidates, so a read counts once however many nodes it covers. Needs the reads (INPUT impgd, impgw or syng).
  A graph read whose mate is not among the reads of the region is left out (reads.py), when the other reads have mates: it lies off the true pair 22 times more often (single.py). SYNG keeps these reads.
  ln L(i, j) = sum over fragments ln(c_i + c_j + e1 [a mate fits i or j] + e0) - g x rho x (l_i + l_j) [+ 30 x cosine of impg, only for SYNG]
  c_i   copies of the fragment on i. A mate fits i when i holds the path of a place of the mate that is less than 5 points under its best place (points = aligned bases - 5 x edits), c_i = the mate with fewer copies.
        SYNG: a mate fits when i holds as many of its syncmers as the best candidate, only the syncmers that impg uses.
  e1 e0 outlier part, 0.01 (1 + E) and 0.003 (1 + 1.5 E) (refit.py), SYNG 0.00165 (1 + 30 E) and 0.00222 (1 + 30 E), E = edits (syncmers) that the worse mate lacks at its best place
  rho   fragments per base of one haplotype, from the used nodes that every candidate has once (under 1,000 bases or 20 syncmers of such nodes: the median of the other regions of the person)
  g     0.75, SYNG 0.5: the sequence that differs between candidates gets fewer reads than the sequence that all have (absent.py)
  l_i   bases of i, a read start that shares no 31-mer with GRCh38 counts 0.1 (lost.py), because the recruitment looks for reads on GRCh38
Rule nodes: only the counts that impg has today. ln L = used nodes + 2 x used edges + 0.1 x (masked nodes + 2 x masked edges), each feature ln(0.99 NB(x, depth x copies in the pair) + 0.01 NB with any other number of copies), variance of the depth 0.2.
Call: the pair with the highest expected number of right haplotypes. Probability of a pair = L^(1/tau) / sum, tau = 1 (nodes 4). A haplotype is right when it is nearly equal, that is when the bases of the nodes that only one of the two has are under 1 in 2,000. Of the pairs within 0.03 of the best one, the highest likelihood.
Before: reads.py INPUT PROCESSES TEST (syngk for syng) and, for impgd and impgw, lost.py INPUT TEST PROCESSES. run.sh does all.   Usage: depth.py RULE INPUT TEST PROCESSES > calls.tsv"""
import os, sys, time, numpy as np, numba as nb
from types import SimpleNamespace
from concurrent.futures import ProcessPoolExecutor
from scipy.special import gammaln
G = '/moosefs/guarracino/impg-paper/genotype-above-2x'; D = f'{G}/ideas/depth'
PANEL = {'cmrg-hgsvc': 'cmrg-new', 'cmrg-new': 'cmrg-new', 'sv-hprc': 'sv-new', 'sv-new': 'sv-new', 'sv-hgsvc': 'sv-hgsvc'}   # the four CMRG tests of the 38 people have the panel cmrg-hprc
BIN, MID = np.array([0, 1, 2, 3, 5, 8, 12, 20]), np.array([0, 1, 2, 3.5, 6, 9.5, 15, 22])
def log(m): print(f"[{time.strftime('%FT%T%z')}] {m}", file=sys.stderr, flush=True)
def bases(n): a, b = n.split('(')[0].rsplit(':', 1)[1].split('-'); return abs(int(b) - int(a))
def core(a):   # region, coverage of one haplotype of every person on the used nodes that every candidate has once, None when these are under 1,000 bases (20 syncmers)
    inp, test, region = a; z = np.load(f'{G}/feat/{inp}/{test}/{region}.npz'); c = z['isnode'] & z['kept']; c[c] = (z['M'][:, c] == 1).all(0); L = np.ones(c.sum()) if inp == 'syng' else z['length'][c].astype(float); return region, int(L.sum()), dict(zip(map(str, z['samples']), (z['X'][:, c].astype(float) * L).sum(1) / L.sum() / 2)) if L.sum() >= (20 if inp == 'syng' else 1000) else None
def load(inp, test, region, depth):
    z = np.load(f'{G}/feat/{inp}/{test}/{region}.npz'); R = SimpleNamespace(inp=inp, test=test, region=region, names=[str(n) for n in z['names']], samples=[str(s) for s in z['samples']], M=z['M'].astype('i8'), X=z['X'].astype(float), used=z['kept'], node=z['isnode'], L=z['length'].astype(float))
    if inp == 'syng': R.L = np.where(R.node, 1., 0.)
    R.len = np.array([bases(n) for n in R.names], float); R.I, R.J = np.triu_indices(len(R.names)); path = np.array([n.rsplit(':', 1)[0] for n in R.names])
    if inp == 'syng': k = (R.I == R.J) | (path[R.I] != path[R.J]); R.I, R.J = R.I[k], R.J[k]   # as impg: two places of one sequence are no pair
    R.depth = np.array([depth[s] for s in R.samples]); return R   # coverage of one haplotype
@nb.njit(cache=True, fastmath=True)
def fragments(lo, hi, b, N, I, J, e1, e0):   # people x pairs: sum over groups of equal fragments
    o = np.zeros((N.shape[0], len(I)))
    for p in range(len(I)):
        x, y, u, v = lo[I[p]], lo[J[p]], hi[I[p]], hi[J[p]]
        for g in range(lo.shape[1]):
            c = float(x[g]) + y[g] + e0[b[g]] + (e1[b[g]] if u[g] | v[g] else 0.); t = np.log(c)
            for s in range(N.shape[0]): o[s, p] += N[s, g] * t
    return o
def points(R):
    z = np.load(f"{D}/cache/reads/{'syngk' if R.inp == 'syng' else R.inp}/{R.test}/{R.region}.npz"); k = np.flatnonzero((z['a'] > 0) | (R.inp != 'syng')); k = k[np.lexsort((z['mate'][k], z['frag'][k]))]; f, U = z['frag'][k], z['U']
    i = np.flatnonzero(np.diff(f, prepend=-1)); two = np.diff(np.append(i, len(f))) > 1; j = np.where(two, i + 1, i); a, e, s = z['a'][k], z['e'][k].astype(int), z['s'][k][i]; b = np.searchsorted(BIN, np.maximum(e[i], e[j]), side='right') - 1; A = np.sort(np.stack([a[i], a[j]], 1), 1)
    v, g = np.unique(np.column_stack([A, b]), axis=0, return_inverse=True); N = np.zeros((len(R.samples), len(v))); np.add.at(N, (s, g.ravel()), 1); P, Q = U[v[:, 0]], U[v[:, 1]]; lo, hi = np.minimum(P, Q), ((P > 0) | (Q > 0)).astype('u1'); tell = (lo != lo[:, :1]).any(1) | (hi != hi[:, :1]).any(1)   # the others are equal for every pair
    e1, e0 = (.00165 * (1 + 30 * MID), .00222 * (1 + 30 * MID)) if R.inp == 'syng' else (.01 * (1 + MID), .003 * (1 + 1.5 * MID)); LL = fragments(np.ascontiguousarray(lo[tell].T), np.ascontiguousarray(hi[tell].T), v[tell, 2], np.ascontiguousarray(N[:, tell]), R.I, R.J, e1, e0)
    if R.inp == 'syng': l, r, g = R.len, 88, .5   # a read of 150 bases holds a syncmer of 63 at 88 places
    else: q = np.load(f"{D}/cache/lost/{R.inp}/{PANEL.get(R.test, 'cmrg-hprc')}/{R.region}.npz"); assert list(q['names']) == R.names, R.region; l, r, g = R.len - .9 * q['lost'], 150, .75
    LL -= g * (R.depth / r / 2)[:, None] * (l[R.I] + l[R.J]); return LL + (30 * cosine(R) if R.inp == 'syng' else 0), 1., len(i), int(N[:, tell].sum())
def cosine(R):
    k = R.used; M, X = R.M[:, k].astype(float), R.X[:, k]; w = np.log(len(M) / np.maximum((M > 0).sum(0), 1)); d = (X * w) @ M.T; g = (M * w) @ M.T; q = np.diag(g); n = np.sqrt((q[R.I] + q[R.J] + 2 * g[R.I, R.J]).clip(0)) * np.sqrt((X * X * w).sum(1))[:, None]; return np.divide(d[:, R.I] + d[:, R.J], n, out=np.zeros_like(n), where=n > 0)
def nbin(k, m, phi=.2): r = 1 / phi; return gammaln(k + r) - gammaln(r) - gammaln(k + 1) + k * np.log(m / (m + r)) - r * np.log1p(m / r)
def nodes(R):
    e = ~R.node; one = e & R.used & (R.M == 1).all(0); lam = np.maximum(R.depth, 1e-3); le = R.X[:, one].mean(1) / 2 if one.any() else lam; le = np.where(le > 0, le, lam); u = np.where(R.node, np.maximum(R.L / (88 if R.inp == 'syng' else 150), 1), 1.); w = np.where(R.node, 1, 2) * np.where(R.used, 1, .1); C = np.minimum(R.M, 8); LL = np.zeros((len(R.samples), len(R.I)))
    for s in range(len(R.samples)):
        k = R.X[s] * u; m = np.where(R.node, lam[s], le[s]) * u; other = np.logaddexp.reduce([nbin(k, m * v) for v in (.03, .5, 1, 2, 3, 4, 6, 8)]) - np.log(8); T = np.stack([w * np.logaddexp(np.log(.99) + nbin(k, m * max(c, .03)), np.log(.01) + other) for c in range(9)]); LL[s] = add(C, T, R.I, R.J)
    return LL, 4., int(R.used.sum()), int((~R.used).sum())
@nb.njit(cache=True, fastmath=True)
def add(C, T, I, J):
    o = np.zeros(len(I))
    for p in range(len(I)):
        a, b = C[I[p]], C[J[p]]; t = 0.
        for n in range(C.shape[1]): t += T[min(a[n] + b[n], 8), n]
        o[p] = t
    return o
@nb.njit(cache=True)
def unshared(M, L):   # bases of the nodes that i has more often than j
    K = len(M); o = np.zeros((K, K))
    for i in range(K):
        for j in range(K):
            for n in range(M.shape[1]):
                if M[i, n] > M[j, n]: o[i, j] += L[n] * (M[i, n] - M[j, n])
    return o
def near(R): d = unshared(R.M[:, R.node], R.L[R.node] * (.5 if R.inp == 'syng' else 1)); s = np.maximum(d, d.T) / np.minimum(R.len[:, None], R.len[None]) < 1 / 2000; np.fill_diagonal(s, True); return s.astype(float)
def call(LL, I, J, s, tau):   # one person: index of the pair, expected number of right haplotypes
    k = np.flatnonzero(LL >= LL.max() - 12 * tau); p = np.exp((LL[k] - LL.max()) / tau); p /= p.sum(); i, j = I[k], J[k]; E = np.array([(p * np.maximum(s[a, i] + s[b, j], s[a, j] + s[b, i])).sum() for a, b in zip(i, j)]); w = np.flatnonzero(E >= E.max() - .03); c = w[LL[k[w]].argmax()]; return k[c], E[c]
def one(a):
    rule, inp, test, region, depth = a; t0 = time.time(); R = load(inp, test, region, depth); LL, tau, n1, n2 = (points if rule == 'points' else nodes)(R); s = near(R); C = [call(x, R.I, R.J, s, tau) for x in LL]
    return region, [(test, p, region, R.names[R.I[c]], R.names[R.J[c]], f'{LL[q, c]:.4f}', f'{e:.4f}') for q, (p, (c, e)) in enumerate(zip(R.samples, C))], (len(R.names), n1, n2, time.time() - t0)
if __name__ == '__main__':
    rule, inp, test, n = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]); assert rule in ('points', 'nodes'); reg = sorted(f[:-4] for f in os.listdir(f'{G}/feat/{inp}/{test}') if f.endswith('.npz')); log(f'start rule {rule}, input {inp}, test {test}, {len(reg)} regions, {n} processes'); print('test', 'sample', 'region', 'name_1', 'name_2', 'log_likelihood', 'expected_right', sep='\t'); c = 0
    with ProcessPoolExecutor(n) as ex:
        W = {r: (b, d) for r, b, d in ex.map(core, [(inp, test, r) for r in reg], chunksize=1)}; every = {}
        for b, d in W.values(): [every.setdefault(s, []).append(x) for s, x in (d or {}).items()]
        person = {s: float(np.median(x)) for s, x in every.items()}; log(f'depth of one haplotype: median person {np.median(list(person.values())):.3f}, taken from the other regions in: {[(r, b) for r, (b, d) in W.items() if d is None]}')
        for r, rows, (k, n1, n2, t) in ex.map(one, [(rule, inp, test, r, W[r][1] or person) for r in reg], chunksize=1):
            for x in rows: print(*x, sep='\t')
            c += len(rows); log(f"{r}: {len(rows)} people, {k} candidates, {W[r][0]} bases (syncmers) that all have once, {n1} {'fragments' if rule == 'points' else 'used features'}, {n2} {'that tell candidates apart' if rule == 'points' else 'masked features'}, {t:.1f} s")
    log(f'end: {c} calls')
