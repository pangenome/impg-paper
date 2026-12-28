#!/usr/bin/env python3
"""Right haplotypes (QV over 33) of new calls beside COSIGT, Locityper and the present impg, counted by scripts/harness.py from the names in the calls (not from the tables of the grids), and the person-regions repaired and spoiled.
Repaired = more right haplotypes than the program beside it, spoiled = fewer.
Usage: compare.py PART OUT_PREFIX RULE...   PART = tune, hold or all, calls in calls/RULE.TEST.tsv.gz
Out: OUT_PREFIX.high.tsv, OUT_PREFIX.change.tsv, OUT_PREFIX.length.tsv (the same counts for short, middle and long regions)"""
import gzip, sys, csv
from common import *
PT, OUT, RULES = sys.argv[1], sys.argv[2], sys.argv[3:]; PART = h.part('cmrg-hprc'); PRG = ('cosigt', 'locityper', 'fastga', 'wfmash', 'syng'); size = lambda r: int(r.split('_')[2]) - int(r.split('_')[1])
R = {r for r in PART if PT == 'all' or PART[r] == PT}; cut = np.quantile([size(r) for r in PART], [1 / 3, 2 / 3]); LEN = {'short': {r for r in R if size(r) <= cut[0]}, 'middle': {r for r in R if cut[0] < size(r) <= cut[1]}, 'long': {r for r in R if size(r) > cut[1]}}
assert not set(RULES) & set(PRG), 'a rule has the name of a program'
nh = lambda v: 0 if v is None or v == 'own' else sum(x > 33 for x in v)
log(f'{PT}: {len(R)} regions, rules {RULES}, length limits {cut.tolist()}')
hi, ch, le = open(f'{OUT}.high.tsv', 'w'), open(f'{OUT}.change.tsv', 'w'), open(f'{OUT}.length.tsv', 'w')
print('part', 'rule', 'test', 'haplotypes', 'over_33', '23_33', '17_23', 'to_17', 'no_call', sep='\t', file=hi); print('part', 'rule', 'test', 'beside', 'person_regions', 'repaired', 'spoiled', 'haplotypes_more', 'haplotypes_fewer', 'difference', 'standard_error_over_regions', sep='\t', file=ch); print('part', 'length', 'rule', 'test', 'haplotypes', 'over_33', sep='\t', file=le)
for t in DEP:
    T = h.truth(t); ST = h.stored(t); A = {p: {k: v and v[2:] for k, v in ST[p].items() if k[1] in R} for p in PRG}
    for u in RULES:
        c = {(x['sample'], x['region']): (x['name_1'], x['name_2']) for x in csv.DictReader(gzip.open(f'{W}/calls/{u}.{t}.tsv.gz', 'rt'), delimiter='\t')}; miss = [k for k in T if k not in c]; assert not miss, (u, t, len(miss), 'person-regions without a row')
        A[u] = h.score(t, {k: v for k, v in c.items() if k in T and k[1] in R}); assert 'own' not in A[u].values() and len(A[u]) == sum(k[1] in R for k in T)
    for p, q in A.items():
        c = h.count(q, R); print(PT, p, t, c['n'], c['high'], c['q23_33'], c['q17_23'], c['to17'], c['none'], sep='\t', file=hi)
        for n, z in LEN.items(): c = h.count(q, z); print(PT, n, p, t, c['n'], c['high'], sep='\t', file=le)
    for u in RULES:
        for p in (*PRG, *(x for x in RULES if x != u)):
            d = [nh(A[u][k]) - nh(A[p][k]) for k in A[u]]; by = collections.Counter(); [by.update({k[1]: x}) for k, x in zip(A[u], d)]; e = np.array([by[r] for r in R], float)   # by is a sum per region
            print(PT, u, t, p, len(d), sum(x > 0 for x in d), sum(x < 0 for x in d), sum(x for x in d if x > 0), -sum(x for x in d if x < 0), sum(d), round(float(np.sqrt(((e - e.mean()) ** 2).sum() * len(e) / (len(e) - 1))), 1), sep='\t', file=ch)
    log(f'{t} done')
hi.close(); ch.close(); le.close(); print(open(f'{OUT}.high.tsv').read(), open(f'{OUT}.change.tsv').read(), open(f'{OUT}.length.tsv').read(), sep='\n')
