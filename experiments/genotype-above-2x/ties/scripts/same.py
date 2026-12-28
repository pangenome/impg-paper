#!/usr/bin/env python3
"""Compares calls of call.py with the stored calls of final.py: same pair of names, largest difference of the score. Usage: same.py RULE.INPUT TEST FILE [RULE.INPUT TEST FILE]..."""
import csv, gzip, sys
C = '/moosefs/guarracino/impg-paper/genotype-above-2x/ideas/ties/calls'
for n, t, f in zip(*[iter(sys.argv[1:])] * 3):
    a, b = ({(x['sample'], x['region']): x for x in csv.DictReader(gzip.open(p, 'rt'), delimiter='\t') if x['test'] == t} for p in (f'{C}/{n}.tsv.gz', f)); s = lambda x: sorted((x['name_1'], x['name_2']))
    print(n, t, 'calls', len(a), len(b), 'same keys', a.keys() == b.keys(), 'same pair', sum(s(a[k]) == s(b[k]) for k in a), 'largest difference of the score', max(abs(float(a[k]['score']) - float(b[k]['score'])) for k in a))
