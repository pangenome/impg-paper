"""Read likelihood of every pair of candidates from words.cpp: copies of every read (or pair of mates) on every candidate, and the words of 150 bases of every candidate, by group (hidden node no / yes x G and C under 65%, under 75%, more).
  W.sums(t, 'reads' or 'pairs', we, wc) -> S1 (sum of ln copies of the reads that the pair of candidates holds), S0 (reads that it does not hold), S2 (pairs of mates with one mate held), J (pairs of mates with each mate on another candidate, a part of S2), n (reads), each group x people x pairs, we and wc = weight of a read by edits (0, 1, 2, 3, 4-5, 6-9, 10+) and by aligned share (95%, 60%, less)
  W.words = words of every pair of candidates, group x pairs; W.rho(t) = reads (pairs of mates) that start per word of one haplotype, from the words that every candidate holds once
  W.pat(t) -> reads on every pattern (people x patterns), a pattern = the words with the same copies in every candidate; W.V copies, W.pos number of words"""
import numpy as np, numba as nb, ties as k
@nb.njit(cache=True, fastmath=True)
def add(N, gr, pe, cl, y, I, J, lg, S0, S1, S2, S3, pairs):
    n = len(I)
    for e in range(len(pe)):
        v = N[cl[e]]; g = gr[cl[e]]; w = np.float32(y[e]); a = S0[g, pe[e]]; b = S1[g, pe[e]]
        if pairs:
            d = S2[g, pe[e]]; h = S3[pe[e]]
            for q in range(n):
                x, z = v[I[q]], v[J[q]]; o = (x < 0) | (z < 0); c = max(x, 0) + max(z, 0); b[q] += w * lg[c]; d[q] += w * ((c == 0) & o); a[q] += w * ((c == 0) & (not o)); h[q] += w * (x + z == -3)
        else:
            for q in range(n):
                c = v[I[q]] + v[J[q]]; a[q] += w * (c == 0); b[q] += w * lg[c]
class Words:
    def __init__(s, R, tests=k.TESTS, path=None, single=None):   # path and single: from call.py, without the patterns
        b = np.fromfile(path or f'{k.O}/data/words/{R.inp}/{R.r}.bin', 'u1'); H, G = b[:8].view('i4'); assert H == R.H; s.G = G; s.R = R; p = 8; s.T = b[p:p + 8 * G * H].copy().view('f8').reshape(G, H); p += 8 * G * H; s.words = s.T[:, R.i] + s.T[:, R.j]; s.d = {}
        for kind in ('reads', 'pairs'):
            n, F = b[p:p + 8].copy().view('i4'); p += 8; w = 12 + 2 * H; c = b[p:p + n * w].reshape(n, w); p += n * w; m = c[:, :12].copy().view('i4'); N = c[:, 12:].copy().view('u2').astype('i4'); N[N == 65535] = -1; N[N == 65534] = -2; assert F == len(tests); y = {}
            for t in tests: z = int(b[p:p + 4].copy().view('i4')[0]); y[t] = b[p + 4:p + 4 + 16 * z].copy().view('i4').reshape(z, 4); p += 4 + 16 * z
            s.d[kind] = m, N, (N == N[:, :1]).all(1), y, np.log(np.maximum(np.arange(2 * max(int(N.max(initial=0)), 1) + 2), 1)).astype('f4')
        assert p == len(b); m, N, lone, y, lg = s.d['reads']; s.once = (N == 1).all(1)
        if single is not None: s.single = single; return
        v = np.load(f'{k.O}/data/pattern/{R.inp}/{R.r}.npz'); s.V, s.pos, s.gc, s.hid = v['vec'].astype('i8'), v['pos'].astype('f8'), v['gc'], v['hid']; s.single = int(s.pos[(s.V == 1).all(1)].sum())
        at = {x.tobytes(): i for i, x in enumerate(v['vec'].astype('i4'))}; s.id = np.array([at.get(x.tobytes(), -1) if c == 0 else -1 for x, c in zip(N, m[:, 1])], 'i8')
    def rho(s, t, kind='reads'):
        m, N, lone, y, lg = s.d['reads']; e = y[t]; a = np.zeros(len(s.R.people)); q = s.once[e[:, 1]] & (m[e[:, 1], 1] == 0); np.add.at(a, e[q, 0], e[q, 2]); r = np.maximum(a, .5) / max(s.single, 1) / 2 if s.single >= 300 else np.bincount(e[:, 0], e[:, 2], len(a)) / s.T.sum(0).mean() / 2
        if kind == 'pairs': n = {x: np.bincount(s.d[x][3][t][:, 0], s.d[x][3][t][:, 2], len(a)) for x in ('reads', 'pairs')}; r = r * n['pairs'] / np.maximum(n['reads'], 1)
        return r
    def pat(s, t, we=(1,) * 7): m, N, lone, y, lg = s.d['reads']; e = y[t]; q = s.id[e[:, 1]] >= 0; Y = np.zeros((len(s.R.people), len(s.pos))); np.add.at(Y, (e[q, 0], s.id[e[q, 1]]), np.array(we)[m[e[q, 1], 0]] * e[q, 2]); return Y
    def sums(s, t, kind='reads', we=(1,) * 7, wc=(1, .3, .3), impure=False):   # impure: only reads without a pattern
        m, N, lone, y, lg = s.d[kind]; e = y[t]; w = (np.array(we)[m[e[:, 1], 0]] * np.array(wc)[m[e[:, 1], 1]] * e[:, 2]).astype('f4'); P, Q = len(s.R.people), len(s.R.i)
        if impure: w = np.where(s.id[e[:, 1]] >= 0, 0, w).astype('f4')
        n = np.zeros((s.G, P)); np.add.at(n, (m[e[:, 1], 2], e[:, 0]), w); u = ~lone[e[:, 1]] & (w > 0); S0, S1 = np.zeros((s.G, P, Q), 'f4'), np.zeros((s.G, P, Q), 'f4'); S2, S3 = (np.zeros((s.G, P, Q), 'f4'), np.zeros((P, Q), 'f4')) if kind == 'pairs' else (np.zeros((1, 1, 1), 'f4'), np.zeros((1, 1), 'f4'))
        add(N, m[:, 2], e[u, 0], e[u, 1], w[u], s.R.i.astype('i4'), s.R.j.astype('i4'), lg, S0, S1, S2, S3, kind == 'pairs'); return S1, S0, S2, S3, n


class SWords(Words):   # the same from swords.cpp (SYNG): copies by syncmers, groups = hidden syncmer no / yes, edits = syncmers of the read that do not fit
    def __init__(s, R, tests=k.TESTS, path=None):
        b = np.fromfile(path or f'{k.O}/data/words/syng/{R.r}.bin', 'u1'); H, G = b[:8].view('i4'); assert H == R.H; s.G = G; s.R = R; p = 8; s.T = b[p:p + 8 * G * H].copy().view('f8').reshape(G, H); p += 8 * G * H; s.single = float(b[p:p + 8].copy().view('f8')[0]); p += 8; s.words = s.T[:, R.i] + s.T[:, R.j]; s.d = {}; s.id = None
        for kind in ('reads', 'pairs'):
            n, F = b[p:p + 8].copy().view('i4'); p += 8; w = 12 + 2 * H; c = b[p:p + n * w].reshape(n, w); p += n * w; m = c[:, :12].copy().view('i4'); N = c[:, 12:].copy().view('u2').astype('i4'); N[N == 65535] = -1; N[N == 65534] = -2; assert F == len(tests); y = {}
            for t in tests: z = int(b[p:p + 4].copy().view('i4')[0]); y[t] = b[p + 4:p + 4 + 16 * z].copy().view('i4').reshape(z, 4); p += 4 + 16 * z
            s.d[kind] = m, N, (N == N[:, :1]).all(1), y, np.log(np.maximum(np.arange(2 * max(int(N.max(initial=0)), 1) + 2), 1)).astype('f4')
        assert p == len(b); s.once = (s.d['reads'][1] == 1).all(1)
