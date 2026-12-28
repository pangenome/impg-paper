"""The rule groups on FastGA reads beside COSIGT, Locityper and the present impg on the tune regions: sample-regions where one has more right haplotypes than the other, and the regions where the rule loses most.
Usage: beside.py   reads calls/groups.impgd.TEST.tune.tsv"""
import collections, csv, sys; sys.path.insert(0, '/moosefs/guarracino/impg-paper/genotype-above-2x/scripts'); import harness as h
hi = lambda v: 0 if v in (None, 'own') else sum(x > 33 for x in v); P = h.part('cmrg-hprc')
print('test', 'program', 'rule_has_more', 'program_has_more', 'haplotypes_that_only_the_program_has', 'regions_where_the_program_has_more', 'first_regions(haplotypes lost)', sep='\t')
for t in ('cmrg-1X', 'cmrg-2X', 'cmrg-5X', 'cmrg-hprc'):
    q = h.score(t, {(x['sample'], x['region']): (x['name_1'], x['name_2']) for x in csv.DictReader(open(f'{h.G}/ideas/reads/calls/groups.impgd.{t}.tune.tsv'), delimiter='\t')})
    for p in ('cosigt', 'locityper', 'fastga', 'syng'):
        S = {k: hi(v and v[2:]) for k, v in h.stored(t)[p].items() if P[k[1]] == 'tune'}; d = {k: hi(q[k]) - S[k] for k in S}; c = collections.Counter()
        for (s, r), x in d.items():
            if x < 0: c[r] -= x
        print(t, p, sum(x > 0 for x in d.values()), sum(x < 0 for x in d.values()), sum(c.values()), len(c), ' '.join(f'{r}({n})' for r, n in c.most_common(6)), sep='\t')
