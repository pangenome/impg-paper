#!/usr/bin/env python3
"""Length of the pair of haplotypes that impg --score read-pairs calls minus the length of the two true ones, for every person and region of the nine tests, FastGA graphs, next to the cosine of impg today.
Usage: length.py OUT.tsv CALLS   CALLS = try.impgd (kappa 0.5) or k75.impgd (0.75) in pairs/out. Groups: worse / better = fewer / more right haplotypes than the cosine, vworse / vbetter = more / fewer very wrong ones"""
import collections, csv, os, statistics as st, sys
from concurrent.futures import ProcessPoolExecutor
G = '/moosefs/guarracino/impg-paper/genotype-above-2x'; sys.path.insert(0, f'{G}/scripts'); import harness as h
O = f'/moosefs/guarracino/tmp/impg-paper/pairs/out/{sys.argv[2]}'
size = lambda n: (lambda x: x[2] - x[1])(h.split(n)); hi = lambda v: sum(x > 33 for x in v); low = lambda v: sum(x <= 17 for x in v)
def call(k):
    t, s, r = k
    for l in open(f'{O}.{t}/{r}/{s}.tsv'):
        if not l.startswith('#'): x = l.rstrip('\n').split('\t'); return tuple(x[9].split(',')) if x[-1] == 'PASS' else None
def test(t):
    T, S = h.truth(t), h.stored(t)['fastga']; K = list(T); C = {k: call((t, *k)) for k in K}; assert all(C.values()); Q = h.score(t, C); o = []
    for k in K:
        a, b = Q[k], S.get(k); q = (0, 2, None) if b is None else (hi(b[2:]), low(b[2:]), sum(map(size, b[:2]))); L = sum(map(size, T[k])); o.append((t, k[1], k[0], hi(a), low(a), q[0], q[1], sum(map(size, C[k])) - L, '' if q[2] is None else q[2] - L, L))
    return o
with ProcessPoolExecutor(9) as ex: R = [x for o in ex.map(test, ('cmrg-1X', 'cmrg-2X', 'cmrg-5X', 'cmrg-hprc', 'cmrg-hgsvc', 'cmrg-new', 'sv-hprc', 'sv-hgsvc', 'sv-new')) for x in o]
with open(sys.argv[1], 'w') as f: print('test', 'region', 'person', 'right', 'very_wrong', 'right_cos', 'very_wrong_cos', 'longer_than_true', 'longer_than_true_cos', 'true', sep='\t', file=f); [print(*x, sep='\t', file=f) for x in R]
def show(n, X):
    d = [x[7] for x in X]; e = [x[8] for x in X if x[8] != '']
    if d: print(n, len(X), 'right', sum(x[3] for x in X), sum(x[5] for x in X), 'median', st.median(d), st.median(e) if e else '', 'over +1 kb', sum(v > 1000 for v in d), sum(v > 1000 for v in e), 'under -1 kb', sum(v < -1000 for v in d), sum(v < -1000 for v in e), sep='\t')
for t in dict.fromkeys(x[0] for x in R):
    X = [x for x in R if x[0] == t]; show(f'{t} all', X); show(f'{t} wrong', [x for x in X if x[3] < 2]); show(f'{t} worse', [x for x in X if x[3] < x[5]]); show(f'{t} better', [x for x in X if x[3] > x[5]]); show(f'{t} vworse', [x for x in X if x[4] > x[6]]); show(f'{t} vbetter', [x for x in X if x[4] < x[6]])
for n, r in (('PDPK1', 'chr16_2532529_2682668'), ('GOLGA6L4', 'chr15_84069272_84428216'), ('CYP2D6', 'chr22_42122284_42152960'), ('C1QTNF3', 'chr5_33974170_34186479')):
    for t in ('cmrg-hprc', 'cmrg-hgsvc', 'cmrg-new', 'sv-hprc', 'sv-hgsvc', 'sv-new'): X = [x for x in R if x[0] == t and x[1] == r]; show(f'{n} {t} wrong', [x for x in X if x[3] < 2]); show(f'{n} {t} worse', [x for x in X if x[3] < x[5]])
