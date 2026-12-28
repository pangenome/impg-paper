#!/usr/bin/env python3
"""Haplotypes over QV 33 and up to QV 17 of calls beside the stored calls of COSIGT, Locityper and the present impg, and the sample-regions repaired and spoiled against the present impg on the same input.
Usage: count.py PART OUT.tsv NAME=INPUT=TEST=CALLS.tsv ...   PART = tune, hold or all, INPUT = fastga, wfmash or syng (the present impg that the calls are compared with)
A SYNG name that no COSIGT sequence overlaps gets its QV from tables/own.tsv (own.py), column own = how many calls have one. A pair that is not in own.tsv stops the script.
SYNG today in cmrg-hgsvc, cmrg-new and sv-hgsvc = impg 5fac78a, as in the paper (features-syng/scores5fac), harness.py has older calls."""
import collections, csv, os, sys
sys.path.insert(0, '/moosefs/guarracino/impg-paper/genotype-above-2x/scripts'); import harness as h
part, out = sys.argv[1:3]; F5 = f'{h.G}/features-syng/scores5fac'
def stored(t):   # {program: {key: (QV, QV) or None}}
    S = {p: {k: v and v[2:] for k, v in c.items()} for p, c in h.stored(t).items()}; f = f'{F5}/{t}.syng.score.tsv'
    if os.path.exists(f):
        T = h.truth(t); n = {(r['sample'], r['region']): (float(r['QV_1']), float(r['QV_2'])) if r['status'] == 'ok' else None for r in csv.DictReader(open(f), delimiter='\t') if not r['status'].startswith('truth_') and (r['sample'], r['region']) in T}; assert len(n) == len(S['syng']), (t, len(n), len(S['syng'])); S['syng'] = n
    return S
OWN = {tuple(x[:4]): max(float(x[4]), 5.) if float(x[4]) < 0 else float(x[4]) for x in (l.rstrip('\n').split('\t') for l in open(f'{h.G}/rule/tables/own.tsv'))}
def score(t, C):
    q = h.score(t, C); n = 0
    for k, v in q.items():
        if v == 'own':
            st = h.SET[t]; m = h.mat(st, k[1]); T = h.truth(t)[k]; V = [[m.q[m.ix(c), m.t[x]] if m.ix(c) is not None else OWN[st, k[1], c, x] for x in T] for c in C[k]]; q[k] = max(((V[0][0], V[1][1]), (V[0][1], V[1][0])), key=sum); n += 1
    return q, n
hi = lambda v: 0 if v is None else sum(x > 33 for x in v)
if __name__ == '__main__':
    J = collections.OrderedDict(); [J.setdefault(a.split('=')[2], []).append(a.split('=')) for a in sys.argv[3:]]; f = open(out, 'w'); C = ('part', 'test', 'rule', 'haplotypes', 'over_33', '23_33', '17_23', 'to_17', 'no_call', 'under_12kb', 'over_33_under_12kb', 'to_17_under_12kb', 'over_12kb', 'over_33_over_12kb', 'to_17_over_12kb', 'repaired', 'spoiled', 'own')
    for g in (f, sys.stdout): print(*C, sep='\t', file=g)
    for t, a in J.items():
        P = h.part(t); R = {r for r in P if part in (P[r], 'all')}; short = {r for r in R if int(r.split('_')[2]) - int(r.split('_')[1]) < 12000}; S = stored(t); K = [k for k in h.truth(t) if k[1] in R]; Q = [(p, {k: S[p].get(k) for k in K}, None, 0) for p in h.PROG]
        for n, p, _, c in a:
            D = {(x['sample'], x['region']): (x['name_1'], x['name_2']) for x in csv.DictReader(open(c), delimiter='\t')}; miss = [k for k in K if k not in D]; assert not miss, f'{c}: {len(miss)} of {len(K)} calls are not there'; q, own = score(t, {k: D[k] for k in K}); Q.append((n, q, p, own))
        for n, q, p, own in Q:
            v = [h.count(q, x) for x in (R, short, R - short)]; to17 = lambda c: c['to17'] + c['none']; rs = [sum(hi(q[k]) > hi(S[p].get(k)) for k in K), sum(hi(q[k]) < hi(S[p].get(k)) for k in K)] if p else ['', '']
            for g in (f, sys.stdout): print(part, t, n, v[0]['n'], v[0]['high'], v[0]['q23_33'], v[0]['q17_23'], v[0]['to17'], v[0]['none'], v[1]['n'], v[1]['high'], to17(v[1]), v[2]['n'], v[2]['high'], to17(v[2]), *rs, own, sep='\t', file=g, flush=True)
