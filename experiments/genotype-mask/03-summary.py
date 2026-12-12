#!/usr/bin/env python3
"""One row per run: score A of the 9 samples, tuned mean (the 8 samples other than the sra.AIS holdout), mean of the 4
positive controls (the tuned mean of genotype-candidates), holdout, and the merge test against 0e25462 and the old default.
Usage: 03-summary.py NAME=DIR...   (DIR holds score/summary.tsv and steps.tsv)"""
import sys
S = ['pos.S288C.10', 'pos.S288C.30', 'pos.AIS.10', 'pos.AIS.30', 'sim.2', 'sim.5', 'sim.10', 'sim.30', 'sra.AIS']
TUNED, POS = S[:8], S[:4]
def tsv(p): return [l.rstrip('\n').split('\t') for l in open(p)]
rows = []
for arg in sys.argv[1:]:
    name, d = arg.split('=', 1)
    stp = tsv(f'{d}/steps.tsv')
    assert all(r[1] == '0' for r in stp), f'{name}: a step failed'
    summ = {r[0]: r for r in tsv(f'{d}/score/summary.tsv')}
    a = {s: float(summ[s][-1]) for s in S}
    rows.append((name, a, sum(a[s] for s in TUNED) / 8, sum(a[s] for s in POS) / 4))
ref = {n: (t, a) for n, a, t, _ in rows}
hdr = ['run'] + [f'A {s}' for s in S] + ['tuned mean (8)', 'pos mean (4)', 'holdout sra.AIS', 'merge test']
print('| ' + ' | '.join(hdr) + ' |'); print('|' + '---|' * len(hdr))
for n, a, t, p in rows:
    test = '-'
    if '0e25462' in ref and 'old' in ref and n not in ('0e25462', 'old'):
        t0, a0 = ref['0e25462']; _, ao = ref['old']
        ok = [t > t0, a['sra.AIS'] >= a0['sra.AIS'], a['sim.5'] >= ao['sim.5']]
        test = 'pass' if all(ok) else 'fail: ' + ', '.join(m for m, o in zip(['tuned mean', 'holdout', 'sim.5'], ok) if not o)
    print('| ' + ' | '.join([n] + [f'{a[s]:.4f}' for s in S] + [f'{t:.4f}', f'{p:.4f}', f"{a['sra.AIS']:.4f}", test]) + ' |')
