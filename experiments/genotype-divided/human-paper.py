#!/usr/bin/env python3
"""The calls of half that hold a divided haplotype: haplotypes with a QV above 33 in the same people and regions for base, half, COSIGT, Locityper and the impg of the paper (stored SYNG calls, where each contig is a candidate of its own).
Usage: human-paper.py COUNT_PY_DIR COUNT_DIR  (Slurm, python of genotype-above-2x/env). Writes COUNT_DIR/divided.tsv, one row per region, and the total"""
import csv, sys; sys.path.insert(0, sys.argv[1]); import count as c; from collections import defaultdict
D = sys.argv[2]; S = {}; N = defaultdict(lambda: defaultdict(int)); high = lambda v: sum(x not in ('NA', None) and float(x) > 33 for x in v)
for r in csv.DictReader(open(f'{D}/changed.tsv'), delimiter='\t'):
    t = r['test']; S.setdefault(t, c.stored(t)); x = S[t].get((r['sample'], r['region']))   # stored() of count.py: the version of the paper in every test
    if ';' not in r['half_call']: continue
    d = next(x for x in r['half_call'].split(',') if ';' in x).split('#haplotype')[0]
    for k in ((r['region'], d), ('all', '.')):
        n = N[k]; n['calls'] += 1; n['paper'] += high(x[2:4]) if x else 0
        for p in ('base', 'half', 'cosigt', 'locityper'): n[p] += high((r[f'{p}_QV_1'], r[f'{p}_QV_2']))
        n['half_all'] += sum(float(r[f'half_QV_{i}']) for i in (1, 2)) > sum(float(r[f'base_QV_{i}']) for i in (1, 2))
with open(f'{D}/divided.tsv', 'w') as f:
    for o in (f, sys.stdout):
        print('region', 'divided_haplotype', 'calls', 'haplotypes', 'paper', 'base', 'half', 'cosigt', 'locityper', 'calls_with_a_higher_QV_in_half', sep='\t', file=o)
        for k, n in sorted(N.items()): print(*k, n['calls'], 2 * n['calls'], *(n[p] for p in ('paper', 'base', 'half', 'cosigt', 'locityper', 'half_all')), sep='\t', file=o)
