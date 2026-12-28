#!/usr/bin/env python3
"""Read starts of every candidate that the recruitment cannot find: the reads of a region come from alignments on GRCh38, so a read of 150 bases is found when it shares one 31-mer or more with the region on GRCh38. The reads of the other starts are there only when they are unmapped (absent.py measures between none and all of them).
Out: cache/lost/INPUT/PANEL/REGION.npz: names, starts, lost (starts without a 31-mer of GRCh38). Sequences are only compared, never written.
Usage: lost.py INPUT TEST PROCESSES   (INPUT impgd or impgw)"""
import os, sys, numpy as np, ev, reads
from concurrent.futures import ProcessPoolExecutor
from kmer import CODE, K, canon
def one(a):
    inp, t, r = a; f = reads.gfa(inp, t, r); sq = {int(c[1]): CODE[np.frombuffer(c[2].strip().encode(), 'u1')] for c in (l.split('\t') for l in open(f) if l[0] == 'S')}; _, P = reads.graph(f); names = sorted(P)
    km = [canon(np.concatenate([sq[abs(x)] if x > 0 else np.where(sq[abs(x)] < 4, 3 - sq[abs(x)], 4)[::-1] for x in P[n]]).astype('u1'), K) for n in names]; g = [k for n, k in zip(names, km) if n.lower().startswith('grch38')]
    if not g: sys.exit(f'{f}: no sequence of GRCh38 among the candidates')
    ref = np.unique(np.concatenate(g)); ref = ref[ref < 1 << 63]; st, lo = [], []
    for k in km: c = np.concatenate([[0], np.cumsum(np.isin(k, ref))]); s = np.arange(max(len(k) - (150 - K), 0)); st.append(len(s)); lo.append(int((c[s + 150 - K + 1] == c[s]).sum()))
    o = f'{ev.D}/cache/lost/{inp}/{reads.PANEL[t]}'; os.makedirs(o, exist_ok=True); np.savez_compressed(f'{o}/{r}.npz', names=names, starts=np.array(st), lost=np.array(lo)); return r, sum(st), sum(lo), max(lo)
if __name__ == '__main__':
    inp, t, n = sys.argv[1], sys.argv[2], int(sys.argv[3]); reg = sorted(f[:-4] for f in os.listdir(f'{ev.G}/feat/{inp}/{t}') if f.endswith('.npz')); ev.log(f'start {inp} {t}, panel {reads.PANEL[t]}, {len(reg)} regions')
    with ProcessPoolExecutor(n) as ex: v = list(ex.map(one, [(inp, t, r) for r in reg], chunksize=1))
    ev.log(f'end: {len(v)} regions, {sum(x[2] for x in v)} of {sum(x[1] for x in v)} starts without a 31-mer of GRCh38, over 300 on one candidate in {sum(x[3] > 300 for x in v)} regions')
