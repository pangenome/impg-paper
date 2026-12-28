"""Right haplotypes (QV over 33) of the calls in calls/, with harness.py, beside the stored calls of impg, and the sample-regions repaired and spoiled. Check: the calls of each person against the true sequences of the next person.
Usage: count.py PART   (hold: only with HOLD=yes)"""
import collections, csv, glob, os, sys; sys.path.insert(0, '/moosefs/guarracino/impg-paper/genotype-above-2x/scripts'); import harness as h
part = sys.argv[1]; assert part == 'tune' or os.environ.get('HOLD') == 'yes'; D = f'{h.G}/ideas/reads'; P = h.part('cmrg-hprc'); T4 = ('cmrg-1X', 'cmrg-2X', 'cmrg-5X', 'cmrg-hprc'); PR = {'impgd': 'fastga', 'impgw': 'wfmash', 'syng': 'syng'}
def score(t, C):   # as harness.score, but when one of the two names has no COSIGT sequence (SYNG) the QV of the other one counts, and this one as not right
    q = h.score(t, C); n = 0
    for k, v in q.items():
        if v != 'own': continue
        m = h.mat(h.SET[t], k[1]); a, b = (m.t[x] for x in h.truth(t)[k]); x = [i for i in map(m.ix, C[k]) if i is not None]; q[k] = (max(m.q[x[0], a], m.q[x[0], b]), 0) if x else (0, 0); n += 1
    return q, n
hi = lambda v: 0 if v in (None, 'own') else sum(x > 33 for x in v); S = {t: {p: {k: v and v[2:] for k, v in c.items() if P[k[1]] == part} for p, c in h.stored(t).items()} for t in T4}
print('rule', 'input', *(f'{a}_{d}' for a in ('high', 'repaired', 'spoiled', 'next_person', 'one_name_without_cosigt_sequence') for d in ('1X', '2X', '5X', '30X')), 'haplotypes', sep='\t')
for p in h.PROG: print(p, 'stored', *(h.count(S[t][p])['high'] for t in T4), *[''] * 16, h.count(S['cmrg-hprc'][p])['n'], sep='\t')
for f in sorted(glob.glob(f'{D}/calls/*.cmrg-hprc.{part}.tsv')):
    rule, inp = os.path.basename(f).split('.')[:2]; O = collections.defaultdict(list); n = set()
    for t in T4:
        C = {(x['sample'], x['region']): (x['name_1'], x['name_2']) for x in csv.DictReader(open(f'{D}/calls/{rule}.{inp}.{t}.{part}.tsv'), delimiter='\t')}; B = S[t][PR[inp]]; q, own = score(t, C); assert set(q) == set(B), f'{rule} {inp} {t}: {len(q)} calls, {len(B)} stored'; people = sorted({s for s, _ in C}); nx = dict(zip(people, people[1:] + people[:1])); c = h.count(q); n.add(c['n'])
        O['high'].append(c['high']); O['own'].append(own); O['rep'].append(sum(hi(q[k]) > hi(B[k]) for k in B)); O['spo'].append(sum(hi(q[k]) < hi(B[k]) for k in B)); O['next'].append(h.count(score(t, {(nx[s], r): v for (s, r), v in C.items()})[0])['high'])
    print(rule, inp, *O['high'], *O['rep'], *O['spo'], *O['next'], *O['own'], *n, sep='\t')
