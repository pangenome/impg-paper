#!/usr/bin/env python3
"""Per region: right haplotypes of the present impg, of the rule, of COSIGT and of Locityper. Usage: regions.py OUT_PREFIX PART NAME=INPUT=TEST=CALLS.tsv ...
OUT_PREFIX.regions.tsv: every region of every test and input. OUT_PREFIX.worse.tsv: only the regions with fewer right haplotypes or more haplotypes with QV up to 17 than the present impg, and a last block with the sums"""
import csv, sys
sys.path.insert(0, __file__.rsplit('/', 1)[0]); from count import h, stored, score, hi
out, part, *A = sys.argv[1:]; C = ('test', 'rule', 'region', 'kb', 'part', 'haplotypes', 'cosigt', 'locityper', 'impg', 'new', 'difference', 'impg_to17', 'new_to17', 'repaired', 'spoiled'); lo = lambda v: 2 if v is None else sum(x <= 17 for x in v); cache = {}
f, g = open(f'{out}.regions.tsv', 'w'), open(f'{out}.worse.tsv', 'w'); [print(*C, sep='\t', file=x) for x in (f, g)]
for n, p, t, c in (a.split('=') for a in A):
    if t not in cache: cache[t] = stored(t), h.part(t), h.truth(t)
    S, P, T = cache[t]; D = {(x['sample'], x['region']): (x['name_1'], x['name_2']) for x in csv.DictReader(open(c), delimiter='\t')}; K = [k for k in T if part in (P[k[1]], 'all')]; q, _ = score(t, {k: D[k] for k in K}); R = {}
    for k in K: R.setdefault(k[1], []).append(k)
    tot = [0] * 5
    for r, ks in sorted(R.items()):
        v = [sum(hi(S[x].get(k)) for k in ks) for x in ('cosigt', 'locityper', p)] + [sum(hi(q[k]) for k in ks)]; b = [sum(lo(S[p].get(k)) for k in ks), sum(lo(q[k]) for k in ks)]; rs = [sum(hi(q[k]) > hi(S[p].get(k)) for k in ks), sum(hi(q[k]) < hi(S[p].get(k)) for k in ks)]
        row = (t, n, r, f"{(int(r.split('_')[2]) - int(r.split('_')[1])) / 1000:.1f}", P[r], 2 * len(ks), *v, v[3] - v[2], *b, *rs); print(*row, sep='\t', file=f); w = v[3] < v[2]; tot = [a + x for a, x in zip(tot, (w, v[3] > v[2], min(v[3] - v[2], 0), max(v[3] - v[2], 0), b[1] > b[0]))]
        if w or b[1] > b[0]: print(*row, sep='\t', file=g)
    print(f'#sum {t} {n}: {tot[0]} regions with fewer right haplotypes ({tot[2]}), {tot[1]} with more (+{tot[3]}), {tot[4]} with more haplotypes up to QV 17, of {len(R)}', file=g); print(f'{t} {n} {tot} of {len(R)}', flush=True)
