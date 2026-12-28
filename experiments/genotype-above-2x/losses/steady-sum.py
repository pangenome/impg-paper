#!/usr/bin/env python3
"""tables/steady.sum.tsv: right haplotypes of every changed constant on all, tune and hold regions at 5X and 30X, difference to the base, haplotypes up to QV 17, sample-regions repaired and spoiled, regions that gain and lose, called pairs changed. Usage: steady-sum.py"""
import collections; from base import *
P = part('cmrg-hprc'); by = collections.defaultdict(list); [by[r['test'], r['input'], r['parameter'], r['value']].append(r) for r in read(f'{ME}/tables/steady.tsv')]; now = {(r['test'], r['program']): int(r['over_33']) for r in read(f'{ME}/tables/recount.tsv') if r['regions'] == 'all'}
S = lambda v, k, p=None: sum(int(r[k]) for r in v if p is None or P[r['region']] == p); worst = {}
with open(f'{ME}/tables/steady.sum.tsv', 'w') as f:
    print('test', 'input', 'parameter', 'value', 'regions', 'over_33', 'difference', 'over_33_tune', 'over_33_hold', 'to_17', 'repaired', 'spoiled', 'regions_gain', 'regions_lose', 'pairs_changed', 'haplotypes_without_QV', 'locityper', 'cosigt', 'today', sep='\t', file=f)
    for (t, i, k, x), v in sorted(by.items(), key=lambda y: (y[0][1], y[0][0])):
        b = {r['region']: int(r['over_33']) for r in by[t, i, 'base', '']}; d = [int(r['over_33']) - b[r['region']] for r in v]; assert len(v) == len(b) == len(P), (t, i, k, x, len(v)); n = S(v, 'over_33'); worst.setdefault((t, i), []).append((sum(d), k, x, n)) if 'piece' not in k and k != 'base' else 0
        print(t, i, k, x, len(v), n, sum(d), S(v, 'over_33', 'tune'), S(v, 'over_33', 'hold'), S(v, 'to_17'), S(v, 'repaired'), S(v, 'spoiled'), sum(y > 0 for y in d), sum(y < 0 for y in d), S(v, 'pairs_changed'), S(v, 'without_QV'), now[t, 'locityper'], now[t, 'cosigt'], now[t, RULE[f'rule.{i}'][1]], sep='\t', file=f)
for k, v in sorted(worst.items()): print(*k, 'base', sum(int(r['over_33']) for r in by[(*k, 'base', '')]), '| lowest', min(v), '| highest', max(v), '| changes', len(v))
