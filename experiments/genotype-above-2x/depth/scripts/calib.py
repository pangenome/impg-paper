#!/usr/bin/env python3
"""Does the rule know how sure it is? Expected number of right haplotypes of every call (last column of the calls) against the real number, all and by bins of the expected number. Usage: calib.py PART CALLS_FILE..."""
import csv, os, sys, numpy as np, ev
H = ev.harness; B = (0, 1, 1.5, 1.8, 1.95, 2.01); print('part', 'rule', 'test', 'sample-regions', 'expected right haplotypes', 'right haplotypes', *(f'expected {a} to {min(b, 2)}: sample-regions, mean expected, mean right' for a, b in zip(B, B[1:])), sep='\t')
for f in sys.argv[2:]:
    rule, inp, t = os.path.basename(f)[:-4].split('.'); P = H.part(t); T = H.truth(t); C = {(r['sample'], r['region']): r for r in csv.DictReader(open(f), delimiter='\t')}; K = [k for k in T if sys.argv[1] in ('all', P[k[1]])]; q = H.score(t, {k: (C[k]['name_1'], C[k]['name_2']) for k in K}); E = np.array([float(C[k]['expected_right']) for k in K]); g = np.array([0 if q[k] in (None, 'own') else sum(x > 33 for x in q[k]) for k in K]); d = np.digitize(E, B) - 1
    print(sys.argv[1], f'{rule} {inp}', ev.LAB[t], len(K), round(E.sum(), 1), int(g.sum()), *(f'{(d == x).sum()}, {E[d == x].mean() if (d == x).any() else 0:.2f}, {g[d == x].mean() if (d == x).any() else 0:.2f}' for x in range(len(B) - 1)), sep='\t')
