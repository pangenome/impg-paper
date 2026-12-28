#!/usr/bin/env python3
"""Joins the calls of the tune and hold regions to one file per rule and input (calls/RULE.INPUT.tsv.gz) and checks them: one row for every test, person and region, right haplotypes with harness.score on all 326 regions, the same calls against the two haplotypes of the next person (control), and person-regions with more or fewer right haplotypes than Locityper and COSIGT.
Usage: check.py   Out: tables/final.all.tsv, tables/final.control.tsv"""
import collections, csv, glob, gzip, os, numpy as np
import ties as k
h = k.h; C = f'{k.O}/calls'; P = sorted({os.path.basename(f)[:-len('.tune.tsv.gz')] for f in glob.glob(f'{C}/parts/*.tune.tsv.gz')}); part = h.part('cmrg-hprc'); H = lambda v: 0 if v in (None, 'own') else sum(x > 33 for x in v)
A = open(f'{k.O}/tables/final.all.tsv', 'w'); print('input', 'rule', 'depth', 'haplotypes', 'right_all', 'right_tune', 'right_hold', 'calls_without_a_COSIGT_sequence', 'more_than_Locityper', 'fewer_than_Locityper', 'more_than_COSIGT', 'fewer_than_COSIGT', sep='\t', file=A); B = open(f'{k.O}/tables/final.control.tsv', 'w'); print('input', 'rule', 'depth', 'right', 'right_against_the_next_person', sep='\t', file=B)
S = {t: h.stored(t) for t in k.TESTS}
for t in k.TESTS:
    for p in h.PROG: q = {z: v and v[2:] for z, v in S[t][p].items()}; print('stored calls', p, k.DEPTH[t], 2 * len(q), sum(map(H, q.values())), sum(H(v) for z, v in q.items() if part[z[1]] == 'tune'), sum(H(v) for z, v in q.items() if part[z[1]] == 'hold'), '-', *['-'] * 4, sep='\t', file=A)
for n in P:
    rule, inp = n.rsplit('.', 1); rows = []
    for w in ('tune', 'hold'): rows += list(csv.reader(gzip.open(f'{C}/parts/{n}.{w}.tsv.gz', 'rt'), delimiter='\t'))[1:]
    rows.sort(key=lambda x: (k.TESTS.index(x[0]), x[2], x[1])); assert len({tuple(x[:3]) for x in rows}) == len(rows) == 4 * 38 * 326
    with gzip.open(f'{C}/{n}.tsv.gz', 'wt') as f: print('test', 'sample', 'region', 'name_1', 'name_2', 'score', sep='\t', file=f); [print(*x, sep='\t', file=f) for x in rows]
    for t in k.TESTS:
        T = h.truth(t); c = {(x[1], x[2]): (x[3], x[4]) for x in rows if x[0] == t}; q = h.score(t, c); assert set(q) == set(T); L, O = ({z: v and v[2:] for z, v in S[t][p].items()} for p in ('locityper', 'cosigt')); d = [H(q[z]) - H(L[z]) for z in T]; e = [H(q[z]) - H(O[z]) for z in T]
        print(inp, rule, k.DEPTH[t], 2 * len(q), sum(map(H, q.values())), sum(H(v) for z, v in q.items() if part[z[1]] == 'tune'), sum(H(v) for z, v in q.items() if part[z[1]] == 'hold'), sum(v == 'own' for v in q.values()), sum(x > 0 for x in d), sum(x < 0 for x in d), sum(x > 0 for x in e), sum(x < 0 for x in e), sep='\t', file=A)
        by = collections.defaultdict(list); [by[r].append(s) for s, r in sorted(T)]; nx = {(s, r): v[(i + 1) % len(v)] for r, v in by.items() for i, s in enumerate(v)}; w = h.score(t, {(nx[s, r], r): c[s, r] for s, r in T}); print(inp, rule, k.DEPTH[t], sum(map(H, q.values())), sum(map(H, w.values())), sep='\t', file=B)
    print(n, 'rows', len(rows), flush=True)
