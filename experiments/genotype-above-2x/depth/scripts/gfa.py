#!/usr/bin/env python3
"""Order of the nodes on every candidate and GC content of the nodes, from the region graphs. Sequences are only counted, never written.
Out: cache/gfa/INPUT/REGION.npz: names, ptr, walk (signed node ids of candidate i = walk[ptr[i]:ptr[i+1]]), node (ids in the order of the feature files), gc (GC share of the node), gc400 (GC share of the 400 bases around the node, mean over the candidates that visit it), ref (copies on GRCh38), low (share of the node in runs of the same base or dinucleotide of 10 bases or more)
Usage: gfa.py INPUT PROCESSES"""
import os, re, sys, numpy as np, ev, reads
from concurrent.futures import ProcessPoolExecutor
RUN = re.compile(rb'(A{10,}|C{10,}|G{10,}|T{10,}|([ACGT]{2})\2{5,})')
def one(a):
    inp, r = a; f = f'{reads.OLD}/{inp}/{r}/g.gfa'; z = np.load(f'{ev.G}/feat/{inp}/cmrg-hprc/{r}.npz'); names = [str(n) for n in z['names']]; node = np.array([int(k) for k in z['keys'][z['isnode']]]); ln, P = reads.graph(f); at = {n: i for i, n in enumerate(node)}
    sq = {int(c[1]): c[2].strip().upper().encode() for c in (l.split('\t') for l in open(f) if l[0] == 'S')}; isgc = {n: np.isin(np.frombuffer(s, 'u1'), [67, 71]) for n, s in sq.items()}; s = np.zeros(len(node)); w = np.zeros(len(node))
    for n in names:
        p = P[n]; g = np.concatenate([isgc[abs(x)][::1 if x > 0 else -1] for x in p]); c = np.concatenate([[0], np.cumsum(g)]); L = len(g); i = np.arange(L); lo, hi = np.maximum(i - 200, 0), np.minimum(i + 201, L); q = (c[hi] - c[lo]) / (hi - lo); own = np.repeat([at[abs(x)] for x in p], [ln[abs(x)] for x in p]); np.add.at(s, own, q); np.add.at(w, own, 1)
    ref = [i for i, n in enumerate(names) if n.lower().startswith('grch38')]; low = np.array([sum(m.end() - m.start() for m in RUN.finditer(sq[n])) / len(sq[n]) for n in node]); M = z['M'][:, z['isnode']]
    o = f'{ev.D}/cache/gfa/{inp}'; os.makedirs(o, exist_ok=True); np.savez_compressed(f'{o}/{r}.npz', names=names, ptr=np.concatenate([[0], np.cumsum([len(P[n]) for n in names])]), walk=np.concatenate([P[n] for n in names]).astype('i4'), node=node.astype('i4'), gc=np.array([isgc[n].mean() for n in node]).astype('f4'), gc400=(s / np.maximum(w, 1)).astype('f4'), ref=M[ref].sum(0), low=low.astype('f4'), nref=len(ref)); return r, len(names), len(node), len(ref)
if __name__ == '__main__':
    inp, n = sys.argv[1], int(sys.argv[2]); ev.log(f'start {inp}')
    with ProcessPoolExecutor(n) as ex: v = list(ex.map(one, [(inp, r) for r in ev.harness.regions('cmrg-hprc')], chunksize=1))
    ev.log(f'end: {len(v)} regions, {sum(x[3] == 1 for x in v)} with GRCh38 once, {sum(x[3] == 0 for x in v)} without')
