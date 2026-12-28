#!/usr/bin/env python3
"""My calls against the calls of rule.py: same pair of names, and where not, right haplotypes (QV over 33) of both by lookup. Usage: compare.py CALLS_DIR MODE OUT.tsv [TEST...]
The SYNG names without a COSIGT sequence get their QV from rule/tables/own.tsv, a pair that is not there counts in no_qv and not in the sums."""
import csv, glob, os, sys
sys.path.insert(0, '/moosefs/guarracino/impg-paper/genotype-above-2x/scripts'); import harness as h
D, mode, out, *tests = sys.argv[1:]; R = f'{h.G}/rule'; OWN = {}
for l in open(f'{R}/tables/own.tsv'): s, r, n, t, q = l.rstrip('\n').split('\t'); OWN[s, r, n, t] = float(q) if float(q) >= 0 else 5.
def read(f): return {(x['sample'], x['region']): (x['name_1'], x['name_2'], x) for x in csv.DictReader(open(f), delimiter='\t')}
def right(t, k, c):
    st = h.SET[t]; m = h.mat(st, k[1]); T = h.truth(t)[k]; q = [[m.q[m.ix(n), m.t[a]] if m.ix(n) is not None else OWN.get((st, k[1], n, a)) for a in T] for n in c]
    if any(v is None for x in q for v in x): return None
    a, b = (q[0][0], q[1][1]), (q[0][1], q[1][0]); return sum(v > 33 for v in (a if sum(a) >= sum(b) else b))
o = open(out, 'w')
for f in (o, sys.stdout): print('mode', 'test', 'input', 'person_regions', 'same_pair', 'other_pair', 'right_theirs', 'right_mine', 'no_qv', 'counted_person_regions', 'other_pair_counted', 'without_read_pairs', sep='\t', file=f)
for t in tests or list(h.SET):
    for i in ('impgd', 'impgw', 'syng', 'impgd+syng', 'impgw+syng'):
        f = f'{D}/{mode}.{t}.{i}.tsv'
        if not os.path.exists(f): continue
        A, M = read(f"{R}/calls/{'allw' if 'impgw' in i else 'all'}.{t}.rule.{i}.tsv"), read(f); K = [k for k in M if k in A]; assert os.environ.get('REGIONS') or len(K) == len(A), (len(K), len(A), len(M)); T = h.truth(t); same = {k for k in K if sorted(A[k][:2]) == sorted(M[k][:2])}; a = b = no = n = d = 0
        for k in K:
            if k not in T: continue
            n += 1; x = right(t, k, A[k][:2]); y = x if k in same else right(t, k, M[k][:2]); d += k not in same
            if x is None or y is None: no += 1; continue
            a += x; b += y
        for g in (o, sys.stdout): print(mode, t, i, len(K), len(same), len(K) - len(same), a, b, no, n, d, sum(M[k][2]['pairs'] == '0' for k in K), sep='\t', file=g, flush=True)
