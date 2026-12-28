#!/usr/bin/env python3
"""Read starts of every candidate that the recruitment can find: the reads come from alignments on GRCh38, so a read of 150 bases is found when it shares one 31-mer or more with the region on GRCh38. The other starts get their reads only when these are unmapped.
Out: cache/kmer/INPUT/REGION.npz: names, starts, lost (starts without a 31-mer of GRCh38), ptr and flag (for every base of every node, order of the feature file: 1 when a read with its middle there is lost on most of the candidates). Sequences are only compared, never written.
Usage: kmer.py INPUT PROCESSES"""
import os, sys, numpy as np, numba as nb, ev, reads
from concurrent.futures import ProcessPoolExecutor
CODE = np.full(256, 4, 'u1'); CODE[list(b'ACGTacgt')] = [0, 1, 2, 3] * 2; K = 31
@nb.njit(cache=True)
def canon(s, K):   # canonical K-mer of every start, 2^63 where it holds another letter
    n = len(s) - K + 1; o = np.full(max(n, 0), np.uint64(1) << np.uint64(63), np.uint64); f = np.uint64(0); r = np.uint64(0); mask = (np.uint64(1) << np.uint64(2 * K)) - np.uint64(1); run = 0; sh = np.uint64(2 * (K - 1))
    for i in range(len(s)):
        c = np.uint64(s[i])
        if s[i] > 3: run = 0; f = r = np.uint64(0); continue
        run += 1; f = ((f << np.uint64(2)) | c) & mask; r = (r >> np.uint64(2)) | ((np.uint64(3) - c) << sh)
        if run >= K: o[i - K + 1] = min(f, r)
    return o
def one(a):
    inp, r = a; sq = {int(c[1]): CODE[np.frombuffer(c[2].strip().encode(), 'u1')] for c in (l.split('\t') for l in open(f'{reads.OLD}/{inp}/{r}/g.gfa') if l[0] == 'S')}; z = np.load(f'{ev.D}/cache/gfa/{inp}/{r}.npz'); names = [str(n) for n in z['names']]; km = []
    for h in range(len(names)): p = z['walk'][z['ptr'][h]:z['ptr'][h + 1]]; km.append(canon(np.concatenate([sq[abs(x)] if x > 0 else np.where(sq[abs(x)] < 4, 3 - sq[abs(x)], 4)[::-1] for x in p]).astype('u1'), K))
    ref = np.unique(np.concatenate([km[i] for i, n in enumerate(names) if n.lower().startswith('grch38')])); ref = ref[ref < 1 << 63]; st, lo = [], []
    node = z['node']; ln = np.array([len(sq[int(x)]) for x in node]); ptr = np.concatenate([[0], np.cumsum(ln)]); at = {int(x): i for i, x in enumerate(node)}; F = np.zeros((2, ptr[-1]))
    for h, k in enumerate(km):
        c = np.concatenate([[0], np.cumsum(np.isin(k, ref))]); n = max(len(k) - (150 - K), 0); s = np.arange(n); bad = c[s + 150 - K + 1] == c[s]; st.append(n); lo.append(int(bad.sum()))
        p = z['walk'][z['ptr'][h]:z['ptr'][h + 1]]; b = np.concatenate([ptr[at[abs(x)]] + (np.arange(len(sq[abs(x)])) if x > 0 else np.arange(len(sq[abs(x)]))[::-1]) for x in p])[s + 75]; np.add.at(F[0], b, bad); np.add.at(F[1], b, 1)
    o = f'{ev.D}/cache/kmer/{inp}'; os.makedirs(o, exist_ok=True); np.savez_compressed(f'{o}/{r}.npz', names=names, starts=np.array(st), lost=np.array(lo), ptr=ptr, flag=F[0] * 2 > F[1]); return r, max(lo), int(np.ptp(lo)), sum(lo) / max(sum(st), 1)
if __name__ == '__main__':
    inp, n = sys.argv[1], int(sys.argv[2]); ev.log(f'start {inp}')
    with ProcessPoolExecutor(n) as ex: v = list(ex.map(one, [(inp, r) for r in ev.harness.regions('cmrg-hprc')], chunksize=1))
    ev.log(f'end: {len(v)} regions, starts without a 31-mer of GRCh38: {np.mean([x[3] for x in v]):.4f} of all, over 300 on a candidate in {sum(x[1] > 300 for x in v)} regions')
