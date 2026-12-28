#!/usr/bin/env python3
"""Checks of the parts that the score does not use, for every region and read of a panel:
  walks      the walks with positions (genotype-human-new/dump/pos/TEST) are those of the same candidates, in the same order, with the same copies as M
  tests      the tests of one panel and region set have the same candidates, features, mask, copies and anchors
  distance   two neighbours of a read that are an edge of a candidate are as far apart in the read as on a candidate
  mates      strand of the two mates of a pair on the first candidate (reads as sequenced: opposite strands)
Usage: walks.py PROCESSES TEST OTHER_TEST...   (TEST has walks with positions, OTHER_TESTs share its panel and regions)"""
import collections, glob, gzip, io, os, sys, tarfile, time, numpy as np
from concurrent.futures import ProcessPoolExecutor
NP, T, OT = int(sys.argv[1]), sys.argv[2], sys.argv[3:]; X = '/moosefs/guarracino/impg-paper'; F = f'{X}/genotype-above-2x/feat'
def log(m): print(f"[{time.strftime('%F %T %Z')}] walks {T}: {m}", flush=True)
def edge(a, b): return min((a, b), (-b, -a))
def region(r):
    z = np.load(f'{F}/syng/{T}/{r}.npz'); ix = {k: i for i, k in enumerate(z['keys'].tolist())}; names, M, D, S = [], np.zeros_like(z['M']), collections.defaultdict(set), {}
    with tarfile.open(glob.glob(f"{X}/genotype-human-new/dump/pos/{T}/{r.split('_')[0]}.*.tar.gz")[0]) as t:
        for l in io.TextIOWrapper(t.extractfile(f'./grch38_1_{r}.tsv')):
            if l[0] != 'W': continue
            f = l.rstrip('\n').split('\t'); w = [tuple(map(int, a.split(':'))) for a in f[5].split(',')]; i = len(names); names.append(f'{f[1]}:{f[2]}-{f[3]}({f[4]})')
            for a, _ in w: M[i, ix[str(abs(a))]] += 1
            if i == 0: [S.setdefault(abs(a), set()).add(a > 0) for a, _ in w]
            for (a, p), (b, q) in zip(w, w[1:]): k = edge(a, b); M[i, ix['%d,%d' % k]] += 1; D[k].add(abs(q - p))
    c = collections.Counter(regions=1, candidates=len(names), syncmers=int(M[:, z['isnode']].sum()), same_candidates=names == z['names'].tolist(), same_copies=np.array_equal(M, z['M'])); out = {}
    for o in [T] + OT:
        y = np.load(f'{F}/syng/{o}/{r}.npz'); d = out[o] = collections.Counter({'arrays that differ from ' + T: sum(not np.array_equal(z[a], y[a]) for a in ('names', 'anchors', 'keys', 'isnode', 'kept', 'length', 'M'))}); P = {}
        for l in gzip.open(f'{F}/reads/syng/{o}/{r}.tsv.gz', 'rt'):
            if l[0] == '#': continue
            f = l.rstrip('\n').split('\t'); w = [tuple(map(int, a.split(':'))) for a in f[4].split(',')]; d['reads'] += 1; d['positions not rising'] += any(q <= p for (_, p), (_, q) in zip(w, w[1:])); d['syncmer past the end of the read'] += w[-1][1] + 63 > int(f[3])
            for (a, p), (b, q) in zip(w, w[1:]):
                k = edge(a, b)
                if k in D: d['neighbours on an edge'] += 1; d['same distance on a candidate'] += q - p in D[k]
            v = {(a > 0) == next(iter(S[abs(a)])) for a, _ in w if len(S.get(abs(a), ())) == 1}
            if len(v) == 1: P.setdefault((f[0], f[1]), {})[f[2]] = v.pop()
        for v in P.values():
            if len(v) == 2: d['pairs with both mates on the first candidate'] += 1; d['mates on opposite strands'] += v['1'] != v['2']
    return c, out
R = sorted((os.path.basename(p)[:-4] for p in glob.glob(f'{F}/syng/{T}/*.npz')), key=lambda r: int(r.split('_')[1]) - int(r.split('_')[2])); log(f'start: {len(R)} regions, tests {[T] + OT}'); C, O = collections.Counter(), collections.defaultdict(collections.Counter)
with ProcessPoolExecutor(NP) as ex:
    for c, out in ex.map(region, R): C.update(c); [O[o].update(d) for o, d in out.items()]
log(f'walks with positions: {dict(C)}'); [log(f'{o}: {dict(d)}') for o, d in O.items()]
