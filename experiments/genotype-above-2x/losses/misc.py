#!/usr/bin/env python3
"""Other numbers of the part rule counted again: length of the very wrong calls, share of the syncmers that SYNG uses, spoiled person-regions with a longer pair, oracle numbers of the task. Usage: misc.py PROCESSES"""
import collections, statistics, sys; from base import *
from concurrent.futures import ProcessPoolExecutor
def very_wrong(a):
    t, rule = a; T, Q, N, _, _ = scored(t); now = RULE[rule][1]; N5 = N[now]; o = []; size = lambda c: bases(c[0]) + bases(c[1])
    for g, w in (('more very wrong than today', 1), ('fewer', -1)):
        K = [k for k in T if Q[now].get(k) and (lo(Q[rule][k]) - lo(Q[now][k])) * w > 0]; d = [(size(N[rule][k]) - size(T[k]), size(N5[k]) - size(T[k])) for k in K]
        o.append((t, rule, g, len(K), len({k[1] for k in K}), sum(abs(lo(Q[rule][k]) - lo(Q[now][k])) for k in K), *(f'{statistics.median(x[i] for x in d):.0f}' for i in (0, 1)), *(sum(s * x[i] > 1000 for x in d) for i in (0, 1) for s in (1, -1))))
    return o
def used(a):
    t, r, d = a; z = np.load(f'{G}/feat/syng/{t}/{r}.npz'); M, n, k = z['M'].astype('i8'), z['isnode'], z['kept']; return t, M[:, n & k].sum() / M[:, n].sum(), d
def longer(t):   # person-regions with fewer right haplotypes than today, FastGA, in regions that lost at least 3
    T, Q, N, gene, _ = scored(t); d = collections.Counter(); [d.update({k[1]: hi(Q['rule.impgd'][k]) - hi(Q['fastga'][k])}) for k in T]; K = [k for k in T if d[k[1]] <= -3 and hi(Q['rule.impgd'][k]) < hi(Q['fastga'][k])]; x = [sum(map(bases, N['rule.impgd'][k])) - sum(map(bases, N['fastga'][k])) for k in K]
    return t, len(K), sum(y > 1000 for y in x), sum(y < -1000 for y in x), ', '.join(f'{gene[r]} {v}' for r, v in sorted(d.items(), key=lambda y: y[1]) if v <= -3)
with ProcessPoolExecutor(int(sys.argv[1])) as ex:
    print('test', 'rule', 'group', 'person_regions', 'regions', 'haplotypes', 'median_bases_rule_minus_true', 'median_bases_today_minus_true', 'rule_over_1kb_longer', 'rule_over_1kb_shorter', 'today_over_1kb_longer', 'today_over_1kb_shorter', sep='\t')
    for o in ex.map(very_wrong, [(t, r) for t in TESTS for r in ('rule.impgd', 'rule.impgw', 'rule.syng')]): [print(*x, sep='\t') for x in o]
    print('\ntest', 'person_regions_spoiled', 'called_over_1kb_longer_than_today', 'shorter', 'regions', sep='\t')
    for o in ex.map(longer, TESTS): print(*o, sep='\t')
    W = [(r['test'], r['region'], int(r['hap_rule']) - int(r['hap_today'])) for r in read(f'{ME}/tables/where.regions.tsv') if r['rule'] == 'rule.syng']; U = list(ex.map(used, W, chunksize=8)); print('\ntest', 'regions_under_10_percent', 'difference_there', 'regions_from_10_percent', 'difference', sep='\t')
    for t in TESTS: a, b = [x[2] for x in U if x[0] == t and x[1] < .1], [x[2] for x in U if x[0] == t and x[1] >= .1]; print(t, len(a), sum(a), len(b), sum(b), sep='\t')
print('end')
