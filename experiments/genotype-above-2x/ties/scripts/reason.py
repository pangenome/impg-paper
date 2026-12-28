#!/usr/bin/env python3
"""Why impg hides a node of a region graph: low complexity (panplexity, linguistic, k 16, window 100, merge 100) or number of copies (mean visits per path outside Q1/Q3 -/+ 1.5 IQR), as src/commands/genotype.rs of impg 5816381 and panplexity 06f8bf1.
Usage: reason.py PROCESSES   Out: data/reason/PANEL.INPUT/REGION.npz (low, copy: one bool per node, in the order of feat/), stops when low | copy differs from the mask of impg"""
import collections, glob, os, sys, time, numpy as np, numba as nb
from concurrent.futures import ProcessPoolExecutor
G = '/moosefs/guarracino/impg-paper/genotype-above-2x'; O = f'{G}/ideas/ties/data/reason'; GR = {'cmrg-hprc': '/moosefs/guarracino/impg-paper/genotype-human-new/cmrg-hprc/graphs'}
CODE = np.zeros(256, 'u1'); CODE[[ord(c) for c in 'CGTcgt']] = [1, 2, 3, 1, 2, 3]; COMP = np.arange(256, dtype='u1'); COMP[[ord(c) for c in 'ACGTacgt']] = [ord(c) for c in 'TGCATGCA']
@nb.njit(cache=True)
def distinct(s, k, w):   # different k-mers in every window of w bases, step 1
    n = len(s) - k + 1; per = w - k + 1; d = np.zeros(len(s) - w + 2, np.int64); size = 1
    while size < 4 * n: size *= 2
    key = np.full(size, -1, np.int64); pos = np.zeros(size, np.int64); m = 0; mask = (1 << (2 * k)) - 1
    for i in range(len(s)):
        m = ((m << 2) | s[i]) & mask; p = i - k + 1
        if p < 0: continue
        h = (m * 0x9E3779B1) & (size - 1)
        while key[h] != -1 and key[h] != m: h = (h + 1) & (size - 1)
        if key[h] == m and p - pos[h] < per: d[max(0, p - per + 1)] += 1; d[min(pos[h], len(s) - w) + 1] -= 1   # windows with both copies hold one different k-mer less
        key[h] = m; pos[h] = p
    return per - np.cumsum(d)[:-1]
def quart(h, n, p, mult):
    x = p / 100 * (n - 1); lo, hi = int(np.floor(x)), int(np.ceil(x)); c = np.cumsum(h); at = lambda r: float(np.searchsorted(c, r, side='right')) * mult; w = x - lo
    return at(lo) if lo == hi else at(lo) * (1 - w) + at(hi) * w
def graph(f):
    S, P = {}, {}
    for l in open(f, 'rb'):
        c = l.rstrip(b'\n').split(b'\t')
        if c[0] == b'S': S[int(c[1])] = np.frombuffer(c[2], 'u1')
        elif c[0] == b'P': P[c[1].decode()] = [int(x[:-1]) * (1 if x[-1:] == b'+' else -1) for x in c[2].split(b',')]
    return S, P
def low(S, P, nodes, W=100, K=16, MERGE=100):
    C = {}
    for n, w in P.items():
        s = np.concatenate([S[x] if x > 0 else COMP[S[-x]][::-1] for x in w])
        if len(s) > W: C[n] = distinct(CODE[s].astype(np.int64), K, W)
    mult = 1 / (W - K + 1); h = np.bincount(np.concatenate(list(C.values()))); n = int(h.sum()); q1, q3 = quart(h, n, 25., mult), quart(h, n, 75., mult); t = q1 - 1.5 * (q3 - q1); bad = set()
    for p, c in C.items():
        i = np.flatnonzero(c * mult < t)
        if not len(i): continue
        b = np.flatnonzero(i[1:] > i[:-1] + W + MERGE); a, e = i[np.r_[0, b + 1]], i[np.r_[b, len(i) - 1]] + W   # merged regions of low windows
        L = np.array([len(S[abs(x)]) for x in P[p]]); en = np.cumsum(L); st = en - L; r = np.searchsorted(e, st); ok = r < len(e); ok[ok] = a[r[ok]] < en[ok]; bad |= {abs(x) for x, y in zip(P[p], ok) if y}
    return np.array([x in bad for x in nodes]), t
def job(a):
    p, inp, r = a; z = np.load(f'{G}/feat/{inp}/{p}/{r}.npz'); nn = int(z['isnode'].sum()); nodes = [int(k) for k in z['keys'][:nn]]; kept = z['kept'][:nn]; S, P = graph(f'{GR[p]}/{inp}/{r}/g.gfa'); assert sorted(S) == nodes
    lo, t = low(S, P, nodes); v = z['M'][:, :nn].sum(0, dtype=np.int64) / len(z['names']); q1, q3 = np.quantile(v, .25), np.quantile(v, .75); cp = ~((v >= q1 - 1.5 * (q3 - q1)) & (v <= q3 + 1.5 * (q3 - q1)))
    same = ((lo | cp) == ~kept).all(); np.savez_compressed(f'{O}/{p}.{inp}/{r}.npz', low=lo, copy=cp); return p, inp, r, nn, int((~kept).sum()), int((lo & ~cp).sum()), int((cp & ~lo).sum()), int((cp & lo).sum()), round(t, 4), round(q3 + 1.5 * (q3 - q1), 4), int(same)
if __name__ == '__main__':
    J = [(p, i, os.path.basename(f)[:-4]) for p in GR for i in ('impgd', 'impgw') for f in sorted(glob.glob(f'{G}/feat/{i}/{p}/*.npz'))]; [os.makedirs(f'{O}/{p}.{i}', exist_ok=True) for p in GR for i in ('impgd', 'impgw')]
    print(time.strftime('%F %T'), 'graphs', len(J), flush=True); distinct(np.zeros(300, np.int64), 16, 100); C = collections.defaultdict(list)
    with ProcessPoolExecutor(int(sys.argv[1])) as ex, open(f'{O}/reason.tsv', 'w') as o:
        print('panel', 'input', 'region', 'nodes', 'hidden', 'only_low_complexity', 'only_copies', 'both', 'complexity_threshold', 'copies_limit', 'same_mask', sep='\t', file=o)
        for x in ex.map(job, J): print(*x, sep='\t', file=o); C[x[:2]].append(x)
    for k, v in C.items(): print(time.strftime('%F %T'), *k, 'regions', len(v), 'same mask', sum(x[-1] for x in v), 'nodes', sum(x[3] for x in v), 'hidden', sum(x[4] for x in v), 'only low complexity', sum(x[5] for x in v), 'only copies', sum(x[6] for x in v), 'both', sum(x[7] for x in v), 'threshold 1', sum(x[8] >= 1 for x in v), flush=True)
