#!/usr/bin/env python3
"""tables/same.tsv: how often rule.py on another processor calls another pair than the stored one, and what this changes; tables/cause.pairs.tsv: missing and foreign reads of the wrong sample-regions against the right ones of the same region. Usage: same.py CAUSE.tsv..."""
import collections, statistics, sys; from base import *
by = collections.defaultdict(list); [by[r['test'], r['input']].append(r) for f in sys.argv[1:] for r in read(f)]
with open(f'{ME}/tables/same.tsv', 'w') as f, open(f'{ME}/tables/cause.pairs.tsv', 'w') as g:
    print('test', 'input', 'sample_regions', 'other_pair', 'regions', 'other_haplotypes_over_33', 'sum_of_differences', sep='\t', file=f); print('test', 'input', 'wrong_with_both_shares', 'median_missing_wrong', 'median_missing_right_same_region', 'wrong_over_median_of_right', 'median_elsewhere_wrong', 'median_elsewhere_right_same_region', 'elsewhere_wrong_over_median_of_right', sep='\t', file=g)
    for (t, i), v in sorted(by.items(), key=lambda x: (TESTS.index(x[0][0]), x[0][1])):
        o = [r for r in v if r['same_call'] == '0']; d = [int(r['right_of_the_other_call']) - int(r['right']) for r in o]; print(t, i, len(v), len(o), len({r['region'] for r in o}), sum(x != 0 for x in d), sum(d), sep='\t', file=f)
        R = collections.defaultdict(list); [R[r['region']].append(r) for r in v if r['share_missing']]; P = []
        for a in R.values():
            q = [x for x in a if x['state'] == 'right']
            if q: m = [statistics.median(float(x[k]) for x in q) for k in ('share_missing', 'share_elsewhere')]; P += [(float(x['share_missing']), m[0], float(x['share_elsewhere']), m[1]) for x in a if x['state'] == 'wrong']
        c = lambda n: f'{statistics.median(p[n] for p in P):.4f}'; print(t, i, len(P), c(0), c(1), sum(p[0] > p[1] for p in P), c(2), c(3), sum(p[2] > p[3] for p in P), sep='\t', file=g)
