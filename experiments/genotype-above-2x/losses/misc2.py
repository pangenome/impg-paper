#!/usr/bin/env python3
"""More numbers of RULE.md counted again: repaired and spoiled person-regions, the full weight of the length term in why.tsv, the control "simple", CMRG regions under 12 kb. Usage: misc2.py"""
import collections, re; from base import *; D = f'{G}/rule'; C = {}
txt = open(f'{D}/RULE.md').read().split('Person-regions repaired/spoiled')[1].split('\n')[0]
for prog, part_ in re.findall(r'(FastGA|wfmash|SYNG) ((?:[\w-]+ \d+/\d+,? ?)+)', txt):
    for t, a, b in re.findall(r'([\w-]+) (\d+)/(\d+)', part_): C[prog, t] = int(a), int(b)
bad = 0
for t in TESTS:
    T, Q, _, _, _ = scored(t)
    for prog, rule in (('FastGA', 'rule.impgd'), ('wfmash', 'rule.impgw'), ('SYNG', 'rule.syng')):
        d = [hi(Q[rule][k]) - hi(Q[RULE[rule][1]].get(k)) for k in T]; mine = sum(x > 0 for x in d), sum(x < 0 for x in d); bad += mine != C[prog, t]; print(prog, t, 'mine', mine, 'RULE.md', C[prog, t], '' if mine == C[prog, t] else 'DIFFERENT')
print('repaired and spoiled, different:', bad, 'of', len(C))
v = collections.Counter()
for r in read(f'{D}/tables/why.tsv'):
    k = r['test'], r['input']; v[(*k, 'rows')] += 1
    if r['state'] == 'ok': v[(*k, 'today higher with the full weight')] += float(r['of_reads']) + 2 * float(r['of_length']) < 0; v[(*k, 'over 1 kb longer')] += int(r['bases_new']) - int(r['bases_today']) > 1000
[print(*k, n) for k, n in sorted(v.items())]
R = {k[1] for k in stored('cmrg-hprc')[0]}; print('CMRG regions', len(R), 'under 12 kb', sum(kb(r) < 12 for r in R)); R = {k[1] for t in TESTS[6:] for k in stored(t)[0]}; print('SV regions', len(R), 'shortest', min(map(kb, R)))
