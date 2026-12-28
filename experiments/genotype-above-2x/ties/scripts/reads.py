"""Read likelihood of every pair of candidates from the read classes of readclass.cpp.
A pair holds the best alignment of a read c times (copies on both candidates together). For the pair (i, j) and the people of a test we add up, over the reads,
  S0 = reads that the pair does not hold (c = 0), S1 = sum of ln(c) over the reads that it holds, one table per group of reads (edits, aligned share, hidden nodes).
The log likelihood of a Poisson process is then S1 + S0 ln(e) - reads per base and haplotype x (length_i + length_j), e = share of a copy that a read without a place gets."""
import numpy as np, numba as nb, ties as k
EB = 7; CB = 3; HB = 3   # bins of edits (0, 1, 2, 3, 4-5, 6-9, 10+), aligned share (95%, 60%, less), hidden nodes (none, some, only)
@nb.njit(cache=True, fastmath=True)
def add(N, st, pe, cl, y, I, J, lg, S0, S1):
    n = len(I)
    for e in range(len(pe)):
        v = N[cl[e]]; g = st[cl[e]]; w = np.float32(y[e]); a = S0[g, pe[e]]; b = S1[g, pe[e]]
        for q in range(n):
            c = v[I[q]] + v[J[q]]; a[q] += w * (c == 0); b[q] += w * lg[c]
class Reads:
    def __init__(s, R, tests=k.TESTS):
        b = np.fromfile(f'{k.O}/data/reads/{R.inp}/{R.r}.bin', 'u1'); H, n, F = b[:12].view('i4'); assert H == R.H and F == len(tests); w = 12 + 2 * H; c = b[12:12 + n * w].reshape(n, w); m = c[:, :12].copy().view('i4'); s.N = c[:, 12:].copy().view('u2'); s.st = m[:, 0] * CB * HB + m[:, 1] * HB + m[:, 2]; p = 12 + n * w; s.R = R; s.S0, s.S1, s.n, s.bases, s.y = {}, {}, {}, {}, {}
        s.lone = (s.N == s.N[:, :1]).all(1); I, J = R.i.astype('i4'), R.j.astype('i4'); top = 2 * int(s.N.max()) + 1; lg = np.log(np.maximum(np.arange(top + 1), 1)).astype('f4'); N = s.N.astype('i4'); G = EB * CB * HB
        for t in tests:
            z = int(b[p:p + 4].view('i4')[0]); y = b[p + 4:p + 4 + 16 * z].view('i4').reshape(z, 4); p += 4 + 16 * z; s.y[t] = y; P = len(R.people); s.n[t] = np.zeros((G, P)); np.add.at(s.n[t], (s.st[y[:, 1]], y[:, 0]), y[:, 2]); s.bases[t] = np.zeros((G, P)); np.add.at(s.bases[t], (s.st[y[:, 1]], y[:, 0]), y[:, 3])
            q = y[~s.lone[y[:, 1]]]; a, d = np.zeros((G, P, len(I)), 'f4'), np.zeros((G, P, len(I)), 'f4'); add(N, s.st, q[:, 0], q[:, 1], q[:, 2], I, J, lg, a, d); s.S0[t], s.S1[t] = a, d
    def terms(s, t, we=(1,) * EB, wc=(1,) * CB, wh=(1,) * HB):   # weight of a read by its group
        w = (np.array(we)[:, None, None] * np.array(wc)[None, :, None] * np.array(wh)[None, None]).ravel().astype('f4'); u = np.flatnonzero(w); return np.tensordot(w[u], s.S0[t][u], 1), np.tensordot(w[u], s.S1[t][u], 1), w @ s.n[t], w @ s.bases[t]
