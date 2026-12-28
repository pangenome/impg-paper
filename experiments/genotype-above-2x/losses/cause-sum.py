#!/usr/bin/env python3
"""Tables of question 2 from cause.py. Usage: cause-sum.py CAUSE.tsv...
tables/cause.sum.tsv      wrong sample-regions of every test and input by class, all, and those where Locityper or COSIGT is right
tables/cause.count.tsv    the same with the classes of mxsum.py (coverage of the nodes)
tables/cause.regions.tsv  the ten regions of every test and input where Locityper or COSIGT is right most often and the rule is wrong: classes of all wrong sample-regions, length of the calls, and the share of missing and foreign reads in the wrong and in the right sample-regions
tables/cause.length.tsv   length of the called pair against the reference pair in the wrong sample-regions, and what the full length term does"""
import collections, statistics, sys; from base import *
L = ('no candidate', 'no reads', 'same pair', 'hidden', 'tie', 'choice', 'rule', 'reads missing', 'reads elsewhere', 'either', 'both', 'other'); X = [r for f in sys.argv[1:] for r in read(f)]; by = collections.defaultdict(list); [by[r['test'], r['input']].append(r) for r in X]; gene = {t: stored(t)[3] for t in TESTS}
f1, f2, f3, f4 = (open(f'{ME}/tables/cause.{n}.tsv', 'w') for n in ('sum', 'count', 'regions', 'length')); N = ('missing', 'missing and extra', 'extra', 'favour the true pair'); med = lambda v: f'{statistics.median(v):.3g}' if v else 'NA'
print('test', 'input', 'group', 'sample_regions', *(l.replace(' ', '_') for l in L), 'either_with_more_by_the_missing', sep='\t', file=f1); print('test', 'input', 'group', 'sample_regions', *(l.replace(' ', '_') for l in N), 'without_a_comparison', sep='\t', file=f2)
print('test', 'input', 'region', 'gene', 'kb', 'sample_regions', 'wrong', 'one_of_the_two_right_rule_wrong', 'locityper_right', 'cosigt_right', *(l.replace(' ', '_') for l in L), 'called_over_1kb_longer', 'called_over_1kb_shorter', 'median_bases_called_minus_true', 'share_missing_wrong', 'share_missing_right', 'share_elsewhere_wrong', 'share_elsewhere_right', sep='\t', file=f3)
print('test', 'input', 'wrong_with_a_comparison', 'called_over_1kb_longer', 'called_over_1kb_shorter', 'median_bases_called_minus_true', 'D_under_0', 'of_these_D_over_0_with_full_length_term', 'D_expected_reads_under_0', 'of_these_over_0_with_full_length_term', sep='\t', file=f4)
for (t, i), v in sorted(by.items(), key=lambda x: (TESTS.index(x[0][0]), x[0][1])):
    W = [r for r in v if r['state'] == 'wrong']; other = lambda r: int(r['locityper']) >= int(r['target']) or int(r['cosigt']) >= int(r['target'])
    for g, w in (('wrong', W), ('wrong, one of the two right', [r for r in W if other(r)]), ('right', [r for r in v if r['state'] == 'right'])):
        c = collections.Counter(r['class'] for r in w); assert g == 'right' or set(c) <= set(L), c; both = [r for r in w if r['class'] == 'either']; g == 'right' or print(t, i, g, len(w), *(c[l] for l in L), sum(float(r['D_missing_filled']) > float(r['D_elsewhere_cut']) for r in both), sep='\t', file=f1); c = collections.Counter(r['count'] for r in w); print(t, i, g, len(w), *(c[l] for l in N), c[''], sep='\t', file=f2)
    R = collections.defaultdict(list); [R[r['region']].append(r) for r in v]; s = sorted(R, key=lambda r: (-sum(x['state'] == 'wrong' and other(x) for x in R[r]), r))
    for r in s[:10]:
        a = R[r]; w = [x for x in a if x['state'] == 'wrong']; c = collections.Counter(x['class'] for x in w); d = [int(x['bases_called_minus_true']) for x in w if x['D']]; o = [x for x in w if other(x)]
        if o: print(t, i, r, gene[t][r], f'{kb(r):.1f}', len(a), len(w), len(o), sum(int(x['locityper']) >= int(x['target']) for x in o), sum(int(x['cosigt']) >= int(x['target']) for x in o), *(c[l] for l in L), sum(x > 1000 for x in d), sum(x < -1000 for x in d), med(d), *(med([float(x[k]) for x in a if x['state'] == g and x[k]]) for k in ('share_missing', 'share_elsewhere') for g in ('wrong', 'right')), sep='\t', file=f3)
    C = [r for r in W if r['D']]; d = [int(r['bases_called_minus_true']) for r in C]; n = [r for r in C if float(r['D']) < 0]; e = [r for r in C if float(r['D_expected_reads']) < 0]; print(t, i, len(C), sum(x > 1000 for x in d), sum(x < -1000 for x in d), med(d), len(n), sum(float(r['D_full_length_term']) > 0 for r in n), len(e), sum(float(r['D_expected_reads_full_length_term']) > 0 for r in e), sep='\t', file=f4)
print(len(X), 'sample-regions read')
