#!/usr/bin/env python3
"""Where the present calls on FastGA and on SYNG are right or wrong and what the fixed rules do there, the best of the two present calls, and the regions where a rule and Locityper differ most.
Usage: cross.py OUT_PREFIX   Out: OUT_PREFIX.classes.tsv, OUT_PREFIX.regions.tsv (all 326 regions, all depths)"""
import csv, gzip, sys
from common import *
OUT = sys.argv[1]; PART = h.part('cmrg-hprc'); RULES = ('cosines', 'one.syng', 'two'); size = lambda r: int(r.split('_')[2]) - int(r.split('_')[1]); nh = lambda v: 0 if v is None else sum(x > 33 for x in v); A, B = open(f'{OUT}.classes.tsv', 'w'), open(f'{OUT}.regions.tsv', 'w')
print('part', 'test', 'present_calls', 'person_regions', 'haplotypes', 'right_fastga', 'right_syng', *(f'right_{u}' for u in RULES), 'right_locityper', sep='\t', file=A); print('part', 'test', 'region', 'length', 'haplotypes', 'right_fastga', 'right_syng', *(f'right_{u}' for u in RULES), 'right_locityper', sep='\t', file=B)
for t in DEP:
    T = h.truth(t); ST = h.stored(t); S = {p: {k: nh(ST[p][k] and ST[p][k][2:]) for k in T} for p in ('fastga', 'syng', 'locityper')}
    for u in RULES: c = {(x['sample'], x['region']): (x['name_1'], x['name_2']) for x in csv.DictReader(gzip.open(f'{W}/calls/{u}.{t}.tsv.gz', 'rt'), delimiter='\t')}; S[u] = {k: nh(v) for k, v in h.score(t, {k: c[k] for k in T}).items()}
    order = ('fastga', 'syng', *RULES, 'locityper')
    for part in ('tune', 'hold'):
        K = [k for k in T if PART[k[1]] == part]; cl = collections.defaultdict(list); [cl['both the same count, 2' if S['fastga'][k] == S['syng'][k] == 2 else 'both the same count, 0 or 1' if S['fastga'][k] == S['syng'][k] else 'FastGA more' if S['fastga'][k] > S['syng'][k] else 'SYNG more'].append(k) for k in K]
        for n, ks in [*sorted(cl.items()), ('all', K)]: print(part, t, n, len(ks), 2 * len(ks), *(sum(S[p][k] for k in ks) for p in order), sep='\t', file=A)
        best = sum(max(S['fastga'][k], S['syng'][k]) for k in K); print(part, t, 'best of the two present calls', len(K), 2 * len(K), best, best, *(sum(S[p][k] for k in K) for p in order[2:]), sep='\t', file=A)
    by = collections.defaultdict(list); [by[k[1]].append(k) for k in T]
    for r, ks in sorted(by.items()): print(PART[r], t, r, size(r), 2 * len(ks), *(sum(S[p][k] for k in ks) for p in order), sep='\t', file=B)
A.close(); B.close(); print(open(f'{OUT}.classes.tsv').read()); X = list(csv.DictReader(open(f'{OUT}.regions.tsv'), delimiter='\t'))
for t in DEP:
    d = sorted([(int(x['right_two']) - int(x['right_locityper']), x['region'], x['part'], int(x['length']), int(x['haplotypes']), int(x['right_two']), int(x['right_locityper'])) for x in X if x['test'] == t]); n = [x[0] for x in d]
    print(t, 'regions: rule better', sum(x > 0 for x in n), 'equal', sum(x == 0 for x in n), 'Locityper better', sum(x < 0 for x in n), 'haplotypes', sum(x for x in n if x > 0), -sum(x for x in n if x < 0)); print('   Locityper better most:', *d[:8], sep='\n      '); print('   rule better most:', *d[-5:], sep='\n      ')
