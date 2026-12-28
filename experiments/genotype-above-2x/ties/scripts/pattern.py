#!/usr/bin/env python3
"""Expected reads of a candidate, split by pattern. Every position of a candidate starts one read of W = 150 bases. Positions whose 150 bases occur the same number of times in every candidate are one pattern.
Out: data/pattern/INPUT/REGION.npz with vec (patterns x candidates, copies), pos (number of different 150-base words of the pattern), gc (their mean share of G and C), hid (share of the words that touch a hidden node), total (150-base words of each candidate)
Usage: pattern.py PROCESSES INPUT PART..."""
import os, sys, time, numpy as np, numba as nb
from concurrent.futures import ProcessPoolExecutor
import ties as k
from reason import graph, GR, COMP, CODE
W = 150
@nb.njit(cache=True)
def words(s, w):   # hash of every word of w bases, the smaller of both strands
    n = len(s) - w + 1; A = np.uint64(0x9E3779B97F4A7C15); inv = np.uint64(1); o = np.empty(max(n, 0), np.uint64)
    if n <= 0: return o
    x = A   # inverse of A modulo 2^64 (Newton)
    for _ in range(6): x = x * (np.uint64(2) - A * x)
    inv = x; top = np.uint64(1)
    for _ in range(w - 1): top *= A
    f = np.uint64(0); r = np.uint64(0); p = np.uint64(1)
    for i in range(w): f = f * A + np.uint64(s[i] + 1); r = r + np.uint64(4 - s[i]) * p; p *= A
    for i in range(n):
        o[i] = min(f ^ (f >> np.uint64(31)), r ^ (r >> np.uint64(31)))
        if i + w < len(s): f = (f - np.uint64(s[i] + 1) * top) * A + np.uint64(s[i + w] + 1); r = (r - np.uint64(4 - s[i])) * inv + np.uint64(4 - s[i + w]) * top
    return o
def job(a):
    inp, r = a; S, P = graph(f"{GR['cmrg-hprc']}/{inp}/{r}/g.gfa"); names = sorted(P); z = np.load(f'{k.G}/feat/{inp}/cmrg-hprc/{r}.npz'); assert names == [str(n) for n in z['names']]; nn = z['isnode']; hid = {int(x) for x in z['keys'][nn & ~z['kept']]}; H = len(names); h, c, g, u = [], [], [], []
    for i, n in enumerate(names):
        q = [S[x] if x > 0 else COMP[S[-x]][::-1] for x in P[n]]; s = CODE[np.concatenate(q)].astype(np.int64); f = np.repeat([abs(x) in hid for x in P[n]], [len(y) for y in q]); w = words(s, W)
        if not len(w): continue
        gc = np.cumsum(np.r_[0, (s == 1) | (s == 2)]); hc = np.cumsum(np.r_[0, f]); h.append(w); c.append(np.full(len(w), i, 'i4')); g.append((gc[W:] - gc[:-W]) / W); u.append(hc[W:] > hc[:-W])
    h, c, g, u = map(np.concatenate, (h, c, g, u)); w, ix, inv = np.unique(h, return_index=True, return_inverse=True); g, u = g[ix], u[ix]; tot = np.bincount(c, minlength=H)
    e = np.sort(inv.astype('i8') * H + c); key, cnt = np.unique(e, return_counts=True); wi, ci = key // H, key % H; rng = np.random.default_rng(1); R1, R2 = (rng.integers(1, 2 ** 63, H, dtype='u8') for _ in range(2))   # pattern = two random sums over the candidates
    s1 = np.zeros(len(w), 'u8'); s2 = s1.copy(); np.add.at(s1, wi, R1[ci] * cnt.astype('u8')); np.add.at(s2, wi, R2[ci] * cnt.astype('u8')); _, first, pat = np.unique(np.stack([s1, s2], 1), axis=0, return_index=True, return_inverse=True); pat = pat.ravel(); K = len(first)
    vec = np.zeros((K, H), 'u2'); at = np.full(len(w), -1); at[first] = np.arange(K); m = at[wi] >= 0; vec[at[wi[m]], ci[m]] = cnt[m]; pos = np.bincount(pat, minlength=K); np.savez_compressed(f'{k.O}/data/pattern/{inp}/{r}.npz', vec=vec, pos=pos.astype('i4'), gc=(np.bincount(pat, g, K) / pos).astype('f4'), hid=(np.bincount(pat, u, K) / pos).astype('f4'), total=tot)
    assert (vec.astype('i8').T @ pos == tot).all(); return inp, r, H, len(h), len(w), K, float(u.mean())
if __name__ == '__main__':
    for inp in [sys.argv[2]]:
        os.makedirs(f'{k.O}/data/pattern/{inp}', exist_ok=True)
        for p in sys.argv[3:]:
            t0 = time.time(); words(np.zeros(400, np.int64), W)
            with ProcessPoolExecutor(int(sys.argv[1])) as ex: v = list(ex.map(job, [(inp, r) for r in k.part(p)]))
            print(inp, p, 'regions', len(v), 'positions', sum(x[3] for x in v), 'different words', sum(x[4] for x in v), 'patterns', sum(x[5] for x in v), 'largest', max(x[5] for x in v), 'words with a hidden node', round(np.mean([x[6] for x in v]), 3), 'seconds', round(time.time() - t0), flush=True)
