#!/usr/bin/env python3
"""Right haplotypes by the length of the region: fixed rule, present impg, COSIGT, Locityper. Usage: bylen.py PART RULE.INPUT"""
import csv, sys, ev
H = ev.harness; part, name = sys.argv[1:3]; hi = lambda v: 0 if v is None or v == 'own' else sum(x > 33 for x in v); prog = {'impgd': 'fastga', 'impgw': 'wfmash', 'syng': 'syng'}[name.split('.')[1]]; B = ((0, 12000), (12000, 25000), (25000, 50000), (50000, 10**9))
print('part', 'test', 'region length', 'regions', 'haplotypes', name, 'present impg', 'COSIGT', 'Locityper', 'share of right haplotypes in the same order', sep='\t')
for t in ev.CMRG:
    P = H.part(t); T = H.truth(t); C = {(r['sample'], r['region']): (r['name_1'], r['name_2']) for r in csv.DictReader(open(f'{ev.D}/calls/{name}.{t}.tsv'), delimiter='\t')}; K = [k for k in T if part in ('all', P[k[1]])]; q = H.score(t, {k: C[k] for k in K}); st = H.stored(t)
    for a, b in B:
        k = [x for x in K if a <= int(x[1].split('_')[2]) - int(x[1].split('_')[1]) < b]; n = [sum(hi(q[x]) for x in k)] + [sum(hi(st[p][x] and st[p][x][2:]) for x in k) for p in (prog, 'cosigt', 'locityper')]; print(part, ev.LAB[t], f'{a}-{b}' if b < 10**9 else f'{a}+', len({x[1] for x in k}), 2 * len(k), *n, ' '.join(f'{x / 2 / len(k):.3f}' for x in n), sep='\t')
