#!/usr/bin/env python3
"""tables/where.top.tsv: for every test and rule the ten regions where Locityper or COSIGT is right and the rule is wrong most often, and the ten regions with the most of the opposite (the rule right, Locityper or COSIGT wrong). where.regions.INPUT.tsv: where.regions.tsv cut by input"""
import collections; from base import *
R = list(read(f'{ME}/tables/where.regions.tsv')); by = collections.defaultdict(list); [by[r['test'], r['rule']].append(r) for r in R]; C = ('region', 'gene', 'kb', 'part', 'sample_regions', 'locityper_right_rule_wrong', 'rule_right_locityper_wrong', 'cosigt_right_rule_wrong', 'rule_right_cosigt_wrong', 'one_of_the_two_right_rule_wrong', 'today_right_rule_wrong', 'rule_right_today_wrong', 'hap_locityper', 'hap_cosigt', 'hap_today', 'hap_rule')
with open(f'{ME}/tables/where.top.tsv', 'w') as f:
    print('test', 'rule', 'side', *C, sep='\t', file=f)
    for (t, u), v in by.items():
        for side, key in (('others right, rule wrong', lambda r: int(r['one_of_the_two_right_rule_wrong'])), ('rule right, others wrong', lambda r: int(r['rule_right_locityper_wrong']) + int(r['rule_right_cosigt_wrong']))): [print(t, u, side, *(r[c] for c in C), sep='\t', file=f) for r in sorted(v, key=lambda r: (-key(r), r['region']))[:10] if key(r)]
for u in RULE:
    with open(f"{ME}/tables/where.regions.{u}.tsv", 'w') as f: print(*R[0], sep='\t', file=f); [print(*r.values(), sep='\t', file=f) for r in R if r['rule'] == u]
for t in TESTS:   # how many regions hold the losses
    v = sorted((int(r['one_of_the_two_right_rule_wrong']) for r in by[t, 'rule.impgd']), reverse=True); n = sum(v); c = k = 0
    while c < n / 2: c += v[k]; k += 1
    print(t, 'FastGA rule: one of the two right and the rule wrong', n, 'in', sum(x > 0 for x in v), 'regions, half of them in', k)
