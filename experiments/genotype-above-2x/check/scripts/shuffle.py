#!/usr/bin/env python3
"""Control: the calls of each person against the true sequences of another person (20 random orders without a fixed point, seed 1, and the next person of the list), rule and impg today, by lookup. Usage: shuffle.py OUT.tsv
A called sequence without a COSIGT sequence counts as not right in the shuffled count."""
import csv, os, random, sys
sys.path.insert(0, '/moosefs/guarracino/impg-paper/genotype-above-2x/scripts'); import harness as h
F5 = f'{h.G}/features-syng/scores5fac'; NOW = {'impgd': 'fastga', 'impgw': 'wfmash', 'syng': 'syng'}; o = open(sys.argv[1], 'w'); rnd = random.Random(1)
def right(st, r, c, T):
    if c is None: return 0
    m = h.mat(st, r); i, j = m.ix(c[0]), m.ix(c[1]); a, b = m.t[T[0]], m.t[T[1]]; f = lambda i, t: -1. if i is None else float(m.q[i, t]); x, y = (f(i, a), f(j, b)), (f(i, b), f(j, a)); return sum(v > 33 for v in (x if sum(x) >= sum(y) else y))
for g in (o, sys.stdout): print('test', 'input', 'order', 'haplotypes', 'rule_right', 'impg_today_right', 'difference', sep='\t', file=g)
for t in h.SET:
    T = h.truth(t); st = h.SET[t]; P = sorted({k[0] for k in T}); orders = [('own person', {p: p for p in P}), ('next person', {p: P[(i + 1) % len(P)] for i, p in enumerate(P)})]
    while len(orders) < 22:
        q = P[:]; rnd.shuffle(q)
        if all(a != b for a, b in zip(P, q)): orders.append((f'random {len(orders) - 1}', dict(zip(P, q))))
    for i, p in NOW.items():
        A = {(x['sample'], x['region']): (x['name_1'], x['name_2']) for x in csv.DictReader(open(f"{h.G}/rule/calls/{'allw' if i == 'impgw' else 'all'}.{t}.rule.{i}.tsv"), delimiter='\t')}; N = {k: v and v[:2] for k, v in h.stored(t)[p].items()}; f = f'{F5}/{t}.syng.score.tsv'
        if p == 'syng' and os.path.exists(f): N = {(x['sample'], x['region']): (x['pred_1'], x['pred_2']) if x['status'] == 'ok' else None for x in csv.DictReader(open(f), delimiter='\t') if x['method'] == 'syng.x'}
        s = {'rule': [], 'now': []}
        for n, m in orders:
            K = [k for k in T if (m[k[0]], k[1]) in T]; a = sum(right(st, k[1], A[k], T[m[k[0]], k[1]]) for k in K); b = sum(right(st, k[1], N.get(k), T[m[k[0]], k[1]]) for k in K)
            if n.startswith('random'): s['rule'].append((a, b, 2 * len(K)))
            else: [print(t, i, n, 2 * len(K), a, b, a - b, sep='\t', file=g, flush=True) for g in (o, sys.stdout)]
        v = s['rule']; d = sorted(a - b for a, b, _ in v); [print(t, i, f'mean of {len(v)} random orders, difference from {d[0]} to {d[-1]}', round(sum(x[2] for x in v) / len(v), 1), round(sum(x[0] for x in v) / len(v), 1), round(sum(x[1] for x in v) / len(v), 1), round(sum(d) / len(d), 1), sep='\t', file=g, flush=True) for g in (o, sys.stdout)]
