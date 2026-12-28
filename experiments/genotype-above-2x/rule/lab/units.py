"""Scores of all pairs of candidates of a region from the read pairs (fit.cpp), beside the cosine of impg, and the count of right haplotypes by lookup.
  Reg(INPUT, TEST, REGION, TAG)   everything of one region: candidates, fits of the read pairs, features of impg, QVs
  Reg.person(s, etas, out)        dict of H x H matrices and numbers of one person: cos (impg), one (cosine of each candidate alone), ll[eta] (read likelihood), L (bases of the pair), lam (expected read pairs per base and haplotype), n (read pairs)
                                  out = True: the sequences of the person are no candidates (leave one out)
  Reg.first(parts, score)         the pair with the highest score, then the highest cosine, then the order of impg, as rows of Reg.names
  Reg.hi[s][i, j]                 haplotypes over QV 33 of this pair, only to count"""
import math, os, sys, numpy as np, numba as nb
sys.path[:0] = ['/moosefs/guarracino/impg-paper/genotype-above-2x/scripts']; import harness as h
D = f'{h.G}/rule/lab'; TESTS = ('cmrg-1X', 'cmrg-2X', 'cmrg-5X', 'cmrg-hprc'); DEP = {'cmrg-1X': 'd1', 'cmrg-2X': 'd2', 'cmrg-5X': 'd5', 'cmrg-hprc': 'd30'}; TIE = 1e-10; LEFT = float(os.environ.get('LEFT', 1))
VAL = np.where(np.arange(256) == 0, 0, np.exp(np.arange(256) * .05 - 9))   # fit of each code, 180 = one copy
def fits(f):   # the file of fit.cpp
    b = open(f, 'rb').read(); H, R, P, N = np.frombuffer(b, 'i8', 4); o = 32; L = np.frombuffer(b, 'i8', H, o); o += 8 * H; row = np.frombuffer(b, 'u1', R * (H + 1), o).reshape(R, H + 1); o += R * (H + 1)
    ptr = np.frombuffer(b, 'i8', P + 1, o); o += 8 * (P + 1); i = np.frombuffer(b, 'i4', N, o); o += 4 * N; n = np.frombuffer(b, 'i4', N, o); o += 4 * N; t = b[o:].decode().split('\n')[:-1]; assert len(t) == H + P
    return t[:H], t[H:], L.astype(float), row, ptr, i, n
@nb.njit(cache=True, fastmath=True)
def pairs(row, idx, cnt, T, K):   # sum over the rows of count x T[level of the best cost][code i][code j]
    H = row.shape[1] - 1; A = np.zeros((H, H)); c0 = 0.
    for k in range(len(idx)):
        r = row[idx[k]]; w = cnt[k]; t = T[K[r[H]]]; same = True
        for j in range(1, H):
            if r[j] != r[0]: same = False; break
        if same: c0 += w * t[r[0], r[0]]; continue
        for i in range(H):
            u = t[r[i]]
            for j in range(i, H): A[i, j] += w * u[r[j]]
    for i in range(H):
        for j in range(i, H): A[i, j] += c0; A[j, i] = A[i, j]
    return A
def table(eta, alpha=0., step=4, top=6, *_):   # T for a background eta, which counts exp(alpha x cost) more when the best place of the pair of reads has edits. K: level of each code of the cost
    k = np.minimum(np.arange(256) * .1 // step, top - 1).astype('i8'); return np.stack([np.log(eta * math.exp(alpha * step * q) + VAL[:, None] + VAL[None, :]) for q in range(top)]).astype('f4'), k
@nb.njit(cache=True, fastmath=True)
def capped(row, idx, cnt, grp, G, E, U, T, K, lam, P):   # score of all pairs with the read pairs in groups (those that fit the same candidates)
    # grp = group of each row, E = expected positions per group and candidate, U = positions per copy (-1: group of all candidates), k = kappa x lam
    # P = rows (kappa, C, phi, least, model, gate): C = most that one group can cost (0 no limit) if one copy of it expects "least" reads, model 0: score of a group of n reads x 1 / (1 + phi n), but a group that fits all pairs equally counts in full, model 2: every group x 1 / (1 + phi n), model 1: rate of the group is gamma distributed with variance phi, gate: a group with over gate x the reads of the best explanation is left out (0 no gate)
    H = row.shape[1] - 1; O = np.zeros((len(P), H, H)); o = np.argsort(grp); A = np.zeros((H, H)); has = np.zeros(G, np.bool_); kl = P[:, 0] * lam; lin = np.zeros((len(P), H)); far = P[:, 1].copy()
    for q in range(len(P)):
        if far[q] == 0: far[q] = 1e300
    for g in grp: has[g] = True
    for g in range(G):   # groups without reads
        if has[g]: continue
        m = 2 * E[g].max()
        for q in range(len(P)):
            k = kl[q]; f = P[q, 2]
            if P[q, 4] == 1 and f * k * m > .02:
                for i in range(H):
                    for j in range(i, H): O[q, i, j] -= np.log(1 + f * k * (E[g, i] + E[g, j])) / f
                continue
            if k * m > far[q] and k * U[g] >= P[q, 3]:
                for i in range(H):
                    for j in range(i, H): O[q, i, j] += k * (E[g, i] + E[g, j]) - min(k * (E[g, i] + E[g, j]), far[q])   # what the cap gives back
            for i in range(H): lin[q, i] += E[g, i]
    a = 0
    while a < len(o):
        b = a; g = grp[o[a]]; A[:] = 0; n = 0.
        while b < len(o) and grp[o[b]] == g:
            r = row[idx[o[b]]]; w = cnt[o[b]]; t = T[K[r[H]]]; n += w; b += 1
            for i in range(H):
                u = t[r[i]]; x = A[i]
                for j in range(i, H): x[j] += w * u[r[j]]
        a = b; hi = lo = A[0, 0]
        for i in range(H):
            for j in range(i, H): hi = max(hi, A[i, j]); lo = min(lo, A[i, j])
        em = E[g].max(); en = E[g].min(); flat = hi - lo < 1e-6 * n
        for q in range(len(P)):
            k = kl[q]; p = P[q, 2]; C = far[q] if k * U[g] >= P[q, 3] else 1e300; top = -1e300
            if P[q, 5] > 0 and U[g] >= 150 and n > 20 and n > P[q, 5] * 2 * k * em: continue   # reads of other places
            if P[q, 4] == 1 and p > 0:
                for i in range(H):
                    x = A[i]; y = O[q, i]
                    for j in range(i, H): y[j] += x[j] - (n + 1 / p) * np.log(1 + p * k * (E[g, i] + E[g, j]))
                continue
            f = 1 / (1 + p * n)
            if P[q, 4] == 2:
                for i in range(H):
                    x = A[i]; y = O[q, i]; e = k * E[g, i]
                    for j in range(i, H): y[j] += f * (x[j] - e - k * E[g, j])
                continue
            if flat or (f == 1 and hi - lo + 2 * k * (em - en) < C and (C == 1e300 or U[g] <= 0 or n * np.log(n / (k * U[g])) - n - lo + 2 * k * em < C)):   # nothing reaches the cap
                for i in range(H):
                    x = A[i]; y = O[q, i]; e = k * E[g, i]
                    for j in range(i, H): y[j] += x[j] - e - k * E[g, j]
                continue
            for i in range(H):
                x = A[i]; e = k * E[g, i]
                for j in range(i, H): top = max(top, x[j] - e - k * E[g, j])
            if U[g] > 0: top = max(top, n * np.log(n / (k * U[g])) - n)
            for i in range(H):
                x = A[i]; y = O[q, i]; e = k * E[g, i]
                for j in range(i, H): y[j] -= min((top - x[j] + e + k * E[g, j]) * f, C)
    for q in range(len(P)):
        for i in range(H):
            for j in range(i, H): O[q, i, j] -= kl[q] * (lin[q, i] + lin[q, j]); O[q, j, i] = O[q, i, j]
    return O
LEV = np.where(VAL < .3, 0, np.where(VAL < 4.5, np.maximum(1, np.round(VAL)), np.round(4 + 3 * np.log2(np.maximum(VAL, 1) / 4)))).astype('u8'); RND = np.random.default_rng(1).integers(1, 2 ** 63, 4096, 'u8')
BIN = (VAL >= .3).astype('u8')
def group(row): return (BIN[row[:, :-1]] * RND[:row.shape[1] - 1]).sum(1, dtype='u8')   # one number for the set of candidates that hold the place of a read pair
def among(row, c): row = np.concatenate([row[:, c], row[:, -1:]], 1).astype('i2'); m = row[:, :-1].max(1); u = np.where((m > 0) & (m < 180), 180 - m, 0)[:, None]; row[:, :-1] += np.where(row[:, :-1] > 0, u, 0).astype('i2'); return row.astype('u1')   # only the candidates c, the best of them counts as one copy
@nb.njit(cache=True, fastmath=True)
def expect(P, I, J, G):   # expected number of haplotypes that are as good as the true ones, for every pair of the list, when the pairs have the probabilities P. G = is candidate a as good as candidate b
    n = len(P); e = np.zeros(n)
    for x in range(n):
        i, j = I[x], J[x]; t = 0.
        for y in range(n): a, b = I[y], J[y]; t += P[y] * max(G[i, a] + G[j, b], G[i, b] + G[j, a])
        e[x] = t
    return e
def risk(score, G, tau=1., top=400):   # score of the choice with the lowest expected loss: the expected number of good haplotypes for the likely pairs, under -1 for the others
    iu = np.triu_indices(len(score)); v = score[iu]; k = np.argsort(-v, kind='stable')[:top]; p = np.exp(tau * (v[k] - v[k[0]])); m = p > 1e-4; k = k[m]; p = p[m] / p[m].sum(); o = np.full(score.shape, -1.); e = expect(p, iu[0][k], iu[1][k], G); o[iu[0][k], iu[1][k]] = np.round(e, 6) + 1e-9 * (v[k] - v[k[0]]); return o
class Reg:
    def __init__(s, inp, t, r, tag='base', truth=True):   # truth = False: nothing of the true sequences is read, for the calls
        s.inp, s.t, s.r = inp, t, r; z = s.z = dict(np.load(f'{h.G}/feat/{inp}/{t}/{r}.npz')); s.names = [str(n) for n in z['names']]; s.people = [str(x) for x in z['samples']]; s.kept = z['kept']; s.M = z['M'].astype(float); H = s.H = len(s.names); T = h.truth(t) if truth else {}; s.true = {p: T[p, r] for p in s.people if (p, r) in T}
        n, p, s.L, s.row, s.ptr, s.idx, s.cnt = fits(f'{D}/fit/{tag}/{inp}/{t}/{r}.bin'); assert n == s.names, f'{inp} {t} {r}: other candidates'; f = f'{D}/fit/{tag}/{inp}/{"tile" if t in TESTS else "tile." + t}/{r}.bin'; s.tile = None
        if os.path.exists(f): tn = fits(f); assert tn[0] == s.names == tn[1]; s.tile = tn[3], tn[4], tn[5], tn[6]; s.tile_all = group(tn[3])
        s.at = {x: i for i, x in enumerate(p)}; s.hi = {}
        if truth: m = s.mat = h.mat(h.SET[t], r); s.ix = [m.ix(x) for x in s.names]; s.none = np.array([i is None for i in s.ix]); q = m.q[[i or 0 for i in s.ix]]; q[s.none] = -9
        for x, (a, b) in s.true.items():   # haplotypes over 33 of every pair, as pair() of harness.py, the first name of the pair in the rows
            a, b = q[:, m.t[a]], q[:, m.t[b]]; u = (a[:, None] > 33).astype('i1') + (b[None, :] > 33); v = (b[:, None] > 33).astype('i1') + (a[None, :] > 33); s.hi[x] = np.where(a[:, None] + b[None, :] >= b[:, None] + a[None, :], u, v)
        if inp == 'syng': s.path = np.array([x.rsplit(':', 1)[0] for x in s.names]); s.start = np.array([int(x.rsplit(':', 1)[1].split('-')[0]) for x in s.names]); s.allow = (s.path[:, None] != s.path[None, :]) | np.eye(H, dtype=bool)
        else: s.allow = np.ones((H, H), bool); s.order = z['graph_order']
        one = z['isnode'] & (s.M.min(0) == 1) & (s.M.max(0) == 1); s.core = one & s.kept if (one & s.kept).any() else one; s.len = z['length'].astype(float) if inp != 'syng' else np.where(z['isnode'], s.L.sum() / s.M[:, z['isnode']].sum(), 0.); s.who = np.array([x.split('#')[0] for x in s.names]); nd = z['isnode']; N = s.M[:, nd]; ln = s.len[nd] if inp != 'syng' else np.full(nd.sum(), 1 / 2.5)   # a base that differs removes 2.5 syncmers of 63 bases (step 25)
        s.far = np.array([np.maximum((np.maximum(N[i] - N, 0) * ln).sum(1), (np.maximum(N - N[i], 0) * ln).sum(1)) for i in range(H)]); s.share = s.far / np.maximum(np.maximum(s.L[:, None], s.L[None, :]), 1); s.all = s.weights(np.arange(H))   # bases that differ between two candidates, from the nodes of the graph, and their share
    def weights(s, c):   # what the cosine needs for the candidates c
        M = s.M[np.ix_(c, np.flatnonzero(s.kept))]; n = (M > 0).sum(0); w = np.log(len(c) / np.maximum(n, 1)) * (n > 0); return M, w, (M * w) @ M.T
    def cosine(s, x, W):   # cosine of impg for all pairs, and of every candidate alone
        x = x[s.kept].astype(float); M, w, g = W
        if not (w * x).any(): w = np.ones(len(x)); g = M @ M.T
        d = M @ (w * x); q = np.diag(g); n = np.sqrt(np.maximum(q[:, None] + q + 2 * g, 0)); y = math.sqrt((w * x * x).sum()); n1 = np.sqrt(q)
        return np.divide(d[:, None] + d, n * y, out=np.zeros_like(g), where=n * y > 0), np.divide(d, n1 * y, out=np.zeros(len(d)), where=n1 * y > 0)
    def person(s, p, etas=(), alpha=0., tables=None, out=False, caps=()):   # caps: ((eta, alpha), [(kappa, C, phi, least, model, gate), ...]), score with groups in o['cap'][eta, alpha, kappa, C, phi, least, model, gate]
        i = s.at.get(p); x = s.z['X'][s.people.index(p)]; c = np.flatnonzero(s.who != p) if out else np.arange(s.H); cos, one = s.cosine(x, s.weights(c) if out else s.all); a, b = (s.ptr[i], s.ptr[i + 1]) if i is not None else (0, 0); idx, cnt, row = s.idx[a:b], s.cnt[a:b], s.row; n = int(cnt.sum()); L = s.L[c]; o = {'c': c, 'share': s.share[np.ix_(c, c)], 'cos': cos, 'one': one, 'n': n, 'L': L[:, None] + L[None, :]}
        if out: row = among(row[idx], c); idx = np.arange(len(row))
        o['ll'] = {e: pairs(row, idx, cnt, *(tables[e] if tables else table(*(e if isinstance(e, tuple) else (e, alpha))))) for e in etas}
        node = s.z['isnode']; nk = node & s.kept if os.environ.get('BK') == '1' and s.inp == 'syng' else node; bases = float((x[nk] * s.len[nk]).sum()); k = s.core; o['depth'] = float((x[k] * s.len[k]).sum() / s.len[k].sum()) if k.any() else 2 * bases / o['L'].mean()   # reads over a base that every candidate holds once
        o['lam'] = o['depth'] / 2 / (bases / n) if n and bases else 0.; o['cap'] = {}
        if caps and n and o['lam'] > 0:
            tr, tp, ti, tn = s.tile; hp = s.tile_all if not out else None
            if out: tr = among(tr, c); hp = group(tr)
            hr = group(row[idx]) if len(idx) else np.zeros(0, 'u8'); key, inv = np.unique(np.concatenate([hr, hp]), return_inverse=True); gr, gt = inv[:len(hr)], inv[len(hr):]; E = np.zeros((len(key) + 1, len(c))); Z = np.zeros((len(key) + 1, 2))
            for q, i in enumerate(c): a, b = tp[i], tp[i + 1]; np.add.at(E[:, q], gt[ti[a:b]], tn[a:b])
            E[-1] = (L - E.sum(0)) * LEFT; E[-1] -= E[-1].min(); np.add.at(Z[:, 0], gt, VAL[tr[:, :-1]].sum(1));   # the last group makes up for the step of the virtual pairs
            np.add.at(Z[:, 1], gt, 1); U = np.where(Z[:, 0] > 0, E.sum(1) / np.maximum(Z[:, 0] / np.maximum(Z[:, 1], 1), 1e-9), 0); U[:-1][key == RND[:len(c)].sum(dtype='u8')] = -1   # positions of one copy, -1 for the group of all candidates
            for e, P in caps:
                for q, m in zip(P, capped(row, idx, cnt, gr, len(E), E, U, *(tables[e] if tables else table(*e)), o['lam'], np.array([(*q, 0, 0)[:6] for q in P], float))): o['cap'][(*e, *q)] = m
        return o
    def first(s, o, score):
        c, cos, one = o['c'], o['cos'], o['one']; v = np.where(s.allow[np.ix_(c, c)], score, -np.inf); iu = np.triu_indices(len(c)); q = v[iu]; m = q.max(); e = np.flatnonzero(q >= m - TIE * max(1, abs(m)))
        if len(e) > 1: k = cos[iu][e]; e = e[k >= k.max() - TIE]
        P = [(iu[0][k], iu[1][k]) for k in e]; nm = lambda k: s.names[c[k]]
        if s.inp == 'syng':
            rk = lambda k: (-one[k], -s.z['anchors'][c[k]], s.path[c[k]], s.start[c[k]]); i, j = min((tuple(sorted(x, key=rk)) for x in P), key=lambda x: (rk(x[0]), rk(x[1]))) if len(P) > 1 else sorted(P[0], key=rk)
        else: i, j = min(P, key=lambda x: '$'.join(nm(k) for k in sorted(x, key=lambda k: s.order[c[k]]))) if len(P) > 1 else P[0]; i, j = sorted((i, j), key=lambda k: (-round(one[k], 12), nm(k)))
        return c[i], c[j]
