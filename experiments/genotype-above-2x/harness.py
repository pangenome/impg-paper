#!/usr/bin/env python3
"""Shared code of the study "impg genotype above 2X": the stored calls of the five programs, and the count of haplotypes with QV over 33 for any new calls, by lookup in the QV matrices of qvmatrix.py.
  truth(test)        {(sample, region): (true_1, true_2)}, the rows that the tables of the paper count (never HG00514, no relatives of the new people)
  stored(test)       {program: {(sample, region): (name_1, name_2, QV_1, QV_2) or None for no call}}
  score(test, calls) {(sample, region): (QV_1, QV_2) or None}, calls = {(sample, region): (name_1, name_2) or None}, names of COSIGT or of impg (CONTIG:START-END, matched to the COSIGT sequence that overlaps most)
  count(test, q)     dict: n haplotypes, high (QV > 33), q23_33, q17_23, to17, none (no call), over an optional set of regions
  part(region, bed)  'tune' or 'hold' (every other region along the genome)
Usage: harness.py check [TEST...]   counts again every stored call of every program by lookup and compares the sums with the stored QVs"""
import collections, csv, os, re, sys, numpy as np
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
G = '/moosefs/guarracino/impg-paper/genotype-above-2x'; S = f'{G}/in/scores'; PROG = ('cosigt', 'locityper', 'fastga', 'wfmash', 'syng')
SET = {t: 'cmrg-hprc' for t in ('cmrg-hprc', 'cmrg-1X', 'cmrg-2X', 'cmrg-5X')} | {t: t for t in ('cmrg-hgsvc', 'cmrg-new', 'sv-hprc', 'sv-new', 'sv-hgsvc')}   # QV matrices of each test
REL = {'cmrg-new': {'HG01891', 'HG03453'}, 'sv-new': {'HG00731', 'HG00732', 'HG01890', 'HG03452'}}   # relatives in the panel
def files(t):
    one = {'cmrg-hprc': 'r38.score.tsv', 'sv-hgsvc': 'sv.complete.score.tsv'}.get(t)
    return ([(one, {'cosigt', 'fastga', 'wfmash', 'syng'})] if one else [(f'{t}.{p}.score.tsv', {p}) for p in PROG if p != 'locityper']) + [(f'{t}.loc.1.8.2--hd612981_0.score.tsv', {'locityper'})]
def name(m):
    if m == 'cosigt.fair': return 'cosigt'
    x = re.fullmatch(r'graph\.(?:r38|sv|x)\.(fastga|wfmash)|(loc)\.[\d.]+--\w+|(syng)\.(?:r38|sv|x)', m); return x and (x[1] or x[3] or 'locityper')
@lru_cache(None)
def load(t):
    T, C = {}, {p: {} for p in PROG}
    for f, own in files(t):
        for r in csv.DictReader(open(f'{S}/{f}'), delimiter='\t'):
            p = name(r['method'])
            if p not in own or r['status'].startswith('truth_') or r['sample'] == 'HG00514' or r['sample'] in REL.get(t, ()): continue
            k = r['sample'], r['region']; T[k] = r['true_1'], r['true_2']; C[p][k] = (r['pred_1'], r['pred_2'], float(r['QV_1']), float(r['QV_2'])) if r['status'] == 'ok' else None
    return T, C
def truth(t): return load(t)[0]
def stored(t): return load(t)[1]
def split(n): c, x = n.split('(')[0].rsplit(':', 1); a, b = x.split('-'); return c, int(a), int(b)
class Mat:
    def __init__(s, st, region):
        z = np.load(f'{G}/qv/{st}/{region}.npz'); s.names = [str(x) for x in z['panel']]; s.p = {n: i for i, n in enumerate(s.names)}; s.t = {str(n): i for i, n in enumerate(z['truth'])}
        s.q = np.where(z['qv'] < 0, 5, z['qv']); s.len = z['plen']; s.by = collections.defaultdict(list)   # below 0: over 10% apart, QV under 10
        for i, n in enumerate(s.names): c, a, b = split(n); s.by[c].append((a, b, i))
    def ix(s, n):   # row of a call, None when no COSIGT sequence overlaps it
        if n in s.p: return s.p[n]
        c, a, b = split(n); z = max(((min(b, y) - max(a, x), i) for x, y, i in s.by.get(c, ())), default=(0, None)); return z[1] if z[0] > 0 else None
    def pair(s, i, j, a, b):   # the two QVs, best of the two assignments
        q = s.q; return (q[i, a], q[j, b]) if q[i, a] + q[j, b] >= q[i, b] + q[j, a] else (q[i, b], q[j, a])
@lru_cache(2000)
def mat(st, region): return Mat(st, region)
def score(t, calls):
    T = truth(t); o = {}
    for k in sorted(calls, key=lambda k: k[1]):
        if k not in T: continue
        if calls[k] is None: o[k] = None; continue
        m = mat(SET[t], k[1]); i, j = m.ix(calls[k][0]), m.ix(calls[k][1]); a, b = (m.t[x] for x in T[k]); o[k] = 'own' if i is None or j is None else m.pair(i, j, a, b)
    return o
def count(q, regions=None):
    c = collections.Counter()
    for (s, r), v in q.items():
        if regions is not None and r not in regions: continue
        c['n'] += 2
        if v is None or v == 'own': c['none' if v is None else 'own'] += 2; continue
        for x in v: c['high' if x > 33 else 'q23_33' if x > 23 else 'q17_23' if x > 17 else 'to17'] += 1
    return c
def regions(t): return sorted({r for _, r in truth(t)}, key=lambda r: (r.split('_')[0], int(r.split('_')[1])))
def part(t):   # {region: 'tune' or 'hold'}
    return {r: ('tune', 'hold')[i % 2] for i, r in enumerate(regions(t))}
def check(t):
    out = []; have = {r for r in regions(t) if os.path.exists(f'{G}/qv/{SET[t]}/{r}.npz')}
    for p, C in stored(t).items():
        C = {k: v for k, v in C.items() if k[1] in have}; q = score(t, {k: v and v[:2] for k, v in C.items()}); own = sum(v == 'own' for v in q.values())
        for k, v in q.items():
            if v == 'own': q[k] = C[k][2:]
        a, b = count(q), count({k: v and v[2:] for k, v in C.items()}); w = max((abs(sum(q[k]) - C[k][2] - C[k][3]) for k in q if q[k] and min(q[k]) != 5), default=0)
        out.append(f"{t}\t{p}\t{len(have)}/{len(regions(t))}\t{a['n']}\t{a['high']}\t{b['high']}\t{'same' if a == b else 'DIFFERENT'}\t{own}\t{w:.4f}")
    return out
if __name__ == '__main__':
    ts = sys.argv[2:] or list(SET); print('test', 'program', 'regions', 'haplotypes', 'high_by_lookup', 'high_stored', 'classes', 'own_sequence', 'largest_difference_of_the_sum', sep='\t')
    with ProcessPoolExecutor(len(ts)) as ex:
        for o in ex.map(check, ts): print(*o, sep='\n', flush=True)
