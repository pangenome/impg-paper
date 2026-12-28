#!/usr/bin/env python3
"""Right haplotypes (QV over 33) of the calls of depth.py with the shared harness, beside the stored programs, and sample-regions repaired and spoiled against the present impg with the same reads.
Control: the calls of every person counted against the truth of the next person.
Usage: count.py PART CALLS_FILE...   PART = tune, hold or all, file name = RULE.INPUT.TEST.tsv"""
import csv, os, sys, collections, ev
H = ev.harness; part, files = sys.argv[1], sys.argv[2:]; PROG = {'impgd': 'fastga', 'impgw': 'wfmash', 'syng': 'syng'}; B = collections.defaultdict(dict)
hi = lambda v: 0 if v is None or v == 'own' else sum(x > 33 for x in v)
def classes(q): c = H.count(q); return '/'.join(str(c[k]) for k in ('to17', 'q17_23', 'q23_33', 'high', 'none', 'own'))
for f in files:
    rule, inp, test = os.path.basename(f)[:-4].split('.'); P = H.part(test); T = H.truth(test); C = {(r['sample'], r['region']): (r['name_1'], r['name_2']) for r in csv.DictReader(open(f), delimiter='\t')}; K = [k for k in T if part in ('all', P[k[1]])]; miss = [k for k in K if k not in C]; assert not miss, (f, len(miss), miss[:3])
    q = H.score(test, {k: C[k] for k in K}); st = H.stored(test)[PROG[inp]]; old = {k: hi(st[k] and st[k][2:]) for k in K}; new = {k: hi(q[k]) for k in K}; S = sorted({s for s, _ in K}); nxt = {s: S[(i + 1) % len(S)] for i, s in enumerate(S)}; w = H.score(test, {(nxt[s], r): C[s, r] for s, r in K if (nxt[s], r) in T}); w0 = H.score(test, {(nxt[s], r): st[s, r][:2] for s, r in K if (nxt[s], r) in T and st[s, r]})
    B[f'{rule} {inp}'][test] = (sum(new.values()), sum(new[k] > old[k] for k in K), sum(new[k] < old[k] for k in K), f'{sum(map(hi, w.values()))} of {2 * len(w)}', 2 * len(K), sum(old.values()), classes(q), classes({k: st[k] and st[k][2:] for k in K}), f'{sum(map(hi, w0.values()))} of {2 * len(w0)}')
print('part', 'rule', *(f'{ev.LAB[t]}' for t in ev.CMRG), *(f'{x} {ev.LAB[t]}' for x in ('repaired/spoiled', 'present impg', 'haplotypes', 'QV to 17/17 to 23/23 to 33/over 33/no call/own sequence', 'the same for the present impg', 'control: against the truth of the next person', 'the same for the present impg') for t in ev.CMRG), sep='\t')
for r, v in B.items(): g = lambda f: [f(v[t]) if t in v else '-' for t in ev.CMRG]; print(part, r, *g(lambda x: x[0]), *g(lambda x: f'{x[1]}/{x[2]}'), *g(lambda x: x[5]), *g(lambda x: x[4]), *g(lambda x: x[6]), *g(lambda x: x[7]), *g(lambda x: x[3]), *g(lambda x: x[8]), sep='\t')
