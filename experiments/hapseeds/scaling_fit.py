#!/usr/bin/env python3
"""Fit cost = a * N^b (least squares on log-log) of impg align against N haplotypes, per configuration, and extrapolate to
176 haplotypes (scrap135-outgroups). Usage: scaling_fit.py W CONFIG... > scaling.md
Points: N = 12 from cand_timing.tsv (median of 3), N = 24, 48, 96 from scaling.tsv (one run each)."""
import csv, math, statistics, sys
W, cfgs = sys.argv[1], sys.argv[2:]
rd = lambda f: list(csv.reader(open(f'{W}/{f}'), delimiter='\t'))
tm, sc = rd('cand_timing.tsv'), rd('scaling.tsv')
def fit(xs, ys):
    lx, ly = [math.log(x) for x in xs], [math.log(y) for y in ys]; mx, my = statistics.mean(lx), statistics.mean(ly)
    b = sum((a - mx) * (c - my) for a, c in zip(lx, ly)) / sum((a - mx) ** 2 for a in lx); a = my - b * mx
    r2 = 1 - sum((c - (a + b * x)) ** 2 for x, c in zip(lx, ly)) / sum((c - my) ** 2 for c in ly)
    return b, r2, lambda n: math.exp(a + b * math.log(n))
rows = []
for c in cfgs:
    pts = {}
    r12 = [x for x in tm if x[0].rsplit('.', 2)[0] == c]
    pts[12] = [statistics.median(float(x[2]) for x in r12), statistics.median(float(x[3]) + float(x[4]) for x in r12), statistics.median(int(x[5]) for x in r12) / 1048576]
    for x in sc:
        cfg, n, _ = x[0].rsplit('.', 2)
        if cfg == c: pts[int(n)] = [float(x[2]), float(x[3]) + float(x[4]), int(x[5]) / 1048576]
    ns = sorted(pts)
    for i, lab in enumerate(['wall s', 'CPU s', 'peak RSS GB']):
        b, r2, f = fit(ns, [pts[n][i] for n in ns])
        rows.append([c, lab] + [f'{pts[n][i]:,.1f}' for n in ns] + [f'{b:.2f}', f'{r2:.3f}', f'{f(176):,.0f}' if i < 2 else f'{f(176):,.1f}'])
print('| config | cost | ' + ' | '.join(f'N={n}' for n in ns) + ' | exponent b | R^2 (log-log) | predicted N=176 |')
print('|' + '---|' * (len(ns) + 5))
for r in rows: print('| ' + ' | '.join(r) + ' |')
