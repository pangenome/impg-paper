#!/usr/bin/env python3
"""The calls of again.sh on the tune regions: haplotypes over QV 33 beside the numbers that the four ideas reported, and beside their stored calls.
A SYNG name without a COSIGT sequence: the other haplotype counts, this one as not right (as in idea reads), ties counts both as wrong."""
import csv, gzip, os, sys
sys.path.insert(0, '/moosefs/guarracino/impg-paper/genotype-above-2x/scripts'); import harness as h
B = h.G; A = f'{B}/rule/again'; P = h.part('cmrg-hprc'); T4 = ('cmrg-1X', 'cmrg-2X', 'cmrg-5X', 'cmrg-hprc')
def read(f): return {(x['sample'], x['region']): (x['name_1'], x['name_2']) for x in csv.DictReader(gzip.open(f, 'rt') if f.endswith('gz') else open(f), delimiter='\t') if P[x['region']] == 'tune'}
def high(t, C, half=True):
    q = h.score(t, C); n = 0
    for k, v in q.items():
        if v != 'own': n += sum(x > 33 for x in v); continue
        if half: m = h.mat(h.SET[t], k[1]); a, b = (m.t[x] for x in h.truth(t)[k]); x = [i for i in map(m.ix, C[k]) if i is not None]; n += bool(x) and max(m.q[x[0], a], m.q[x[0], b]) > 33
    return n
J = [('ties mate-pairs FastGA', 'ties/mate-pairs.impgd.{}.tsv.gz', f'{B}/ideas/ties/calls/mate-pairs.impgd.tsv.gz', (11437, 11871, 12117, 12197)), ('ties mate-pairs SYNG', 'ties/mate-pairs.syng.{}.tsv.gz', f'{B}/ideas/ties/calls/mate-pairs.syng.tsv.gz', (10808, 11527, 11900, 12086)),
     ('depth points FastGA', 'depth/points.impgd.{}.tsv', B + '/ideas/depth/calls/points.impgd.{}.tsv', (11645, 11937, 12127, 12209)), ('depth points SYNG', 'depth/points.syng.{}.tsv', B + '/ideas/depth/calls/points.syng.{}.tsv', (11067, 11582, 11922, 12067)),
     ('two-inputs two', 'two/two.{}.tsv.gz', B + '/ideas/two-inputs/calls/two.{}.tsv.gz', (11387, 11790, 12030, 12166)), ('two-inputs one.syng', 'two/one.syng.{}.tsv.gz', B + '/ideas/two-inputs/calls/one.syng.{}.tsv.gz', (11087, 11627, 11979, 12176)),
     ('reads groups FastGA', 'reads/calls/groups.impgd.{}.tune.tsv', B + '/ideas/reads/calls/groups.impgd.{}.tune.tsv', (11684, 11989, 12169, 12225)), ('reads groups SYNG', 'reads/calls/groups.syng.{}.tune.tsv', B + '/ideas/reads/calls/groups.syng.{}.tune.tsv', (11129, 11633, 11930, 12086))]
print('rule', 'test', 'reported', 'again', 'calls', 'same_pair_as_the_stored_call', sep='\t')
for n, a, s, rep in J:
    for t, w in zip(T4, rep):
        C = read(f'{A}/{a.format(t)}'); f = s.format(t); O = read(f) if '{}' in s else {(x['sample'], x['region']): (x['name_1'], x['name_2']) for x in csv.DictReader(gzip.open(f, 'rt'), delimiter='\t') if x['test'] == t and P[x['region']] == 'tune'}
        T = h.truth(t); C = {k: v for k, v in C.items() if k in T}; print(n, t, w, high(t, C, 'ties' not in n), len(C), sum(sorted(C[k]) == sorted(O[k]) for k in C), sep='\t', flush=True)
