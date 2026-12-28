#!/usr/bin/env python3
"""Likelihood of the fragments of a person for every pair of candidates (idea depth, reads as points on the pair).
  ln L(i, j) = sum over fragments ln(copies(i) + copies(j) + e1 if i or j holds one mate + e0) - g x rho x (bases of i + bases of j)
  copies = how many times the candidate holds both mates (the mate with fewer copies), e1 and e0 = outlier part, both grow with the edits of the fragment, rho = fragments per base of one haplotype, from the nodes that every candidate has once
  call = the pair with the highest likelihood, or the pair with the most expected right haplotypes (near() says which candidates are nearly equal)"""
import os, numpy as np, numba as nb, ev, simcal
RD = {'impgd': 150., 'impgw': 150., 'syng': 88.}; BIN = np.array([0, 1, 2, 3, 5, 8, 12, 20]); MID = np.array([0, 1, 2, 3.5, 6, 9.5, 15, 22])   # a read of 150 bases holds a syncmer of 63 at 88 places
def eps(k, inp='impgd'): return (k * .003 * (1 + 3 * MID), k * .001 * (1 + 1.5 * MID)) if inp != 'syng' else (k * .0055 * (1 + 30 * MID), k * .0074 * (1 + 30 * MID))   # shares measured by fit.py on the tune regions at 30X
def frags(R, src=None):   # one row per fragment: person, vectors of the two mates, edits of the two mates, node under the middle of the first one
    z = np.load(f'{ev.D}/cache/reads/{src or R.inp}/{R.test}/{R.region}.npz'); S = [str(s) for s in np.load(f'{ev.G}/feat/{R.inp}/{R.test}/{R.region}.npz')['samples']]; at = np.full(256, -1); at[[S.index(s) for s in R.samples]] = np.arange(len(R.samples)); s = at[z['s']]; k = (s >= 0) & ((z['a'] > 0) | (R.inp != 'syng'))
    fr, m, a, e, s = z['frag'][k], z['mate'][k], z['a'][k], z['e'][k].astype(int), s[k]; o = np.lexsort((m, fr)); fr, a, e, s = fr[o], a[o], e[o], s[o]; i = np.flatnonzero(np.concatenate([[True], fr[1:] != fr[:-1]])) if len(fr) else np.zeros(0, int); n = np.diff(np.concatenate([i, [len(fr)]])); j = np.minimum(i + 1, max(len(fr) - 1, 0)); return z['U'], s[i], a[i], np.where(n > 1, a[j], -1), e[i], np.where(n > 1, e[j], -1), z['node'][k][o][i]
def lost(R, src=None):   # fragments whose mates all lie where a read shares no 31-mer with GRCh38 (kmer.py), only for the graph
    z = np.load(f'{ev.D}/cache/reads/{src or R.inp}/{R.test}/{R.region}.npz'); S = [str(s) for s in np.load(f'{ev.G}/feat/{R.inp}/{R.test}/{R.region}.npz')['samples']]; q = np.load(f'{ev.D}/cache/kmer/{R.inp}/{R.region}.npz'); k = np.isin(z['s'], [S.index(s) for s in R.samples]); node = np.load(f'{ev.D}/cache/gfa/{R.inp}/{R.region}.npz')['node']; i = np.searchsorted(node, z['node'][k]); assert (node[i] == z['node'][k]).all(); f = q['flag'][q['ptr'][i] + z['off'][k]]; fr, m = z['frag'][k], z['mate'][k]; o = np.lexsort((m, fr)); fr, f = fr[o], f[o]; i = np.flatnonzero(np.concatenate([[True], fr[1:] != fr[:-1]])); return np.minimum.reduceat(f, i)
def groups(U, fr, S, w=1):   # equal fragments together: copies of both mates (G x K), at least one mate (G x K), bin of edits, people x groups
    q, a1, a2, e1, e2 = fr[:5]; nu = len(U); b = np.searchsorted(BIN, np.maximum(e1, e2), side='right') - 1; lo = np.where(a2 >= 0, np.minimum(a1, a2), a1).astype('i8'); hi = np.where(a2 >= 0, np.maximum(a1, a2), a1).astype('i8'); v, r, g = np.unique((lo * nu + hi) * 8 + b, return_index=True, return_inverse=True); N = np.zeros((S, len(v)), 'f4'); np.add.at(N, (q, g.ravel()), w)
    A, B = U[lo[r]], U[hi[r]]; return np.minimum(A, B), ((A > 0) | (B > 0)).astype('u1'), b[r], N
@nb.njit(cache=True, fastmath=True)
def kernel(lo, hi, b, N, I, J, tab):   # lo, hi: candidates x groups
    P = len(I); G = lo.shape[1]; S = N.shape[0]; o = np.zeros((S, P), np.float64); t = np.empty(G, np.float32)
    for p in range(P):
        a, c, d, e = lo[I[p]], lo[J[p]], hi[I[p]], hi[J[p]]
        for g in range(G): t[g] = tab[b[g], d[g] | e[g], np.int64(a[g]) + c[g]]
        for s in range(S):
            x = 0.; n = N[s]
            for g in range(G): x += n[g] * t[g]
            o[s, p] = x
    return o
def loglik(grp, I, J, e1, e0, cap=510):
    lo, hi, b, N = grp; c = np.minimum(np.arange(511.), cap); tab = np.log(c[None, None] + (np.arange(2)[None, :, None] * e1[:, None, None]) + e0[:, None, None]).astype('f4'); same = (lo == lo[:, :1]).all(1) & (hi == hi[:, :1]).all(1); k = ~same   # fragments that every candidate holds equally change nothing
    return kernel(np.ascontiguousarray(lo[k].T), np.ascontiguousarray(hi[k].T), b[k], np.ascontiguousarray(N[:, k]), I, J, tab)
def rho(R):   # reads per base of one haplotype
    c = R.isnode & R.kept & (R.M.min(0) == 1) & (R.M.max(0) == 1); L = R.length[c].astype(float) if R.inp != 'syng' else np.ones(c.sum())
    if not c.any(): c = R.isnode & (R.X.sum(0) > 0); return np.median(R.X[:, c] / np.maximum(np.median(R.M[:, c], 0), 1), 1) / 2 / RD[R.inp]
    return (R.X[:, c] * L).sum(1) / L.sum() / 2 / RD[R.inp]
@nb.njit(cache=True, fastmath=True)
def expected(LL, I, J, s, tau, cut, delta):   # people x pairs: index of the call, and its expected number of right haplotypes; pairs within delta of the best: the highest likelihood
    S, P = LL.shape; o = np.zeros(S, np.int64); E = np.zeros(S)
    for q in range(S):
        m = LL[q].max(); k = np.flatnonzero(LL[q] >= m - cut * tau); n = len(k); p = np.exp((LL[q][k] - m) / tau); p /= p.sum(); e = np.zeros(n)
        for c in range(n):
            i, j = I[k[c]], J[k[c]]; x = 0.; si, sj = s[i], s[j]
            for t in range(n): a, b = I[k[t]], J[k[t]]; x += p[t] * max(si[a] + sj[b], si[b] + sj[a])
            e[c] = x
        w = np.flatnonzero(e >= e.max() - delta); c = w[LL[q][k[w]].argmax()]; o[q] = k[c]; E[q] = e[c]
    return o, E
def near(R, f=1., c=2000.):   # nearly equal candidates: the bases (or half of the syncmers) that only one of the two has are under 1 in c of the shorter one
    n = R.isnode; L = R.length[n].astype(float) if R.inp != 'syng' else np.full(n.sum(), .5); d = simcal.dist(R.M[:, n].astype('i8'), L); s = (np.maximum(d, d.T) * f / np.minimum(R.len[:, None], R.len[None]) < 1 / c).astype(float); np.fill_diagonal(s, 1); return s
def final(R):   # the two parts of the fixed graph rule, reads and expected reads (as depth.py)
    U, *fr = frags(R); q = np.load(f'{ev.D}/cache/lost/{R.inp}/cmrg-hprc/{R.region}.npz'); l = R.len - .9 * q['lost']; return loglik(groups(U, fr, len(R.samples)), R.I, R.J, .01 * (1 + MID), .003 * (1 + 1.5 * MID)), .75 * rho(R)[:, None] * (l[R.I] + l[R.J]) / 2, l
def out(R, loo):   # pairs with a sequence of the person, for the runs without them
    who = np.array([x.split('#')[0] for x in R.names]); return np.array([(who[R.I] == p) | (who[R.J] == p) for p in R.samples]) if loo else np.zeros((len(R.samples), len(R.I)), bool)
def report(res, r0, tests=ev.CMRG):
    c, N = ev.table(res); print('rule', *(ev.LAB[t] for t in tests), 'sum', f'repaired/spoiled/changed against {r0} at', sep='\t')
    for k in c: d = ev.compare(res, r0, k); print(k, *(c[k][t] for t in tests), sum(c[k].values()), *('/'.join(map(str, d[t])) for t in tests), sep='\t')
    ev.log(f'end, haplotypes {dict(N)}')
