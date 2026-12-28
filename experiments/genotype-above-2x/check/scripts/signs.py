#!/usr/bin/env python3
"""Is the gain larger than chance? Person-regions repaired and spoiled, and regions with more and with fewer right haplotypes, two-sided sign test. Interval of the gain: 2,000 draws of the regions with replacement, seed 1. Usage: signs.py PREFIX OUT.tsv   (PREFIX.pairs.tsv and PREFIX.regions.tsv of recount.py)"""
import csv, sys, numpy as np; from scipy.stats import binomtest
rd = lambda f: list(csv.DictReader(open(f), delimiter='\t')); P, R = rd(f'{sys.argv[1]}.pairs.tsv'), rd(f'{sys.argv[1]}.regions.tsv'); o = open(sys.argv[2], 'w'); g = np.random.default_rng(1)
for f in (o, sys.stdout): print('test', 'input', 'right_today', 'right_rule', 'gain', 'interval_95', 'repaired', 'spoiled', 'p_person_regions', 'regions_more', 'regions_fewer', 'p_regions', 'gain_on_tune_regions', 'gain_on_hold_regions', 'to17_change', sep='\t', file=f)
for x in P:
    v = [r for r in R if r['test'] == x['test'] and r['input'] == x['input']]; d = np.array([int(r['right_rule']) - int(r['right_today']) for r in v]); a, b = int(x['repaired']), int(x['spoiled']); u, w = int((d > 0).sum()), int((d < 0).sum()); s = np.sort(d[g.integers(0, len(d), (2000, len(d)))].sum(1)); h = np.array([r['part'] == 'hold' for r in v])
    for f in (o, sys.stdout): print(x['test'], x['input'], sum(int(r['right_today']) for r in v), sum(int(r['right_rule']) for r in v), d.sum(), f'{s[50]} to {s[1949]}', a, b, f'{binomtest(a, a + b).pvalue:.2g}', u, w, f'{binomtest(u, u + w).pvalue:.2g}', d[~h].sum(), d[h].sum(), sum(int(r['to17_rule']) - int(r['to17_today']) for r in v), sep='\t', file=f)
