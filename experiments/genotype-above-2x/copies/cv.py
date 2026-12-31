#!/usr/bin/env python3
"""Ten-fold cross-validation of the corrections of grid.py over the nine tests. A fold holds whole chromosomes, of the CMRG and of the SV regions. Choice = most right haplotypes minus very wrong ones in the other nine folds.
Usage: cv.py INPUT OUT_DIR   INPUT = impgd or impgw.   Out: folds.tsv, tests.tsv, families.tsv (cross-validation with only some of the corrections allowed), regions.tsv"""
import collections, sys, numpy as np
G = '/moosefs/guarracino/impg-paper/genotype-above-2x'; sys.path.insert(0, f'{G}/scripts'); import harness as h
T = ('cmrg-1X', 'cmrg-2X', 'cmrg-5X', 'cmrg-hprc', 'cmrg-hgsvc', 'cmrg-new', 'sv-hprc', 'sv-hgsvc', 'sv-new'); inp, out = sys.argv[1:]; PR = ({'impgd': 'fastga', 'impgw': 'wfmash'}[inp], 'cosigt', 'locityper')
Z = {t: np.load(f'{G}/copies/out.{inp}/{t}.npz') for t in T}; S = [tuple(x) for x in Z[T[0]]['settings']]; assert all([tuple(x) for x in z['settings']] == S for z in Z.values()); K = [(t, r) for t in T for r in Z[t]['regions']]; at = {k: i for i, k in enumerate(K)}
R, B = (np.concatenate([Z[t][w] for t in T], 1).astype(int) for w in ('right', 'bad')); n = np.concatenate([Z[t]['n'] for t in T]); test = np.array([t for t, _ in K]); P = {p: np.zeros((len(K), 2), int) for p in PR}
for t in T:
    for p in PR:
        for k, v in h.stored(t)[p].items(): P[p][at[t, k[1]]] += (0, 2) if v is None else (sum(x > 33 for x in v[2:]), sum(x <= 17 for x in v[2:]))
for t in T: print('known answer', t, R[0, test == t].sum(), B[0, test == t].sum())
size = collections.Counter(r.split('_')[0] for _, r in K); fold = {}; load = [0] * 10
for c, k in sorted(size.items(), key=lambda x: (-x[1], x[0])): i = load.index(min(load)); fold[c] = i; load[i] += k
F = np.array([fold[r.split('_')[0]] for _, r in K]); W = R - B
def cv(ok):
    ok = np.flatnonzero(ok); a = np.zeros((len(K), 2), int); c = []
    for i in range(10): q = F == i; b = ok[W[ok][:, ~q].sum(1).argmax()]; a[q] = np.stack([R[b], B[b]], 1)[q]; c.append(b)
    return a, c
def table(f, head, rows):
    with open(f'{out}/{f}', 'w') as o:
        for g in (o, sys.stdout): print(*head, sep='\t', file=g); [print(*x, sep='\t', file=g) for x in rows]
base = np.stack([R[0], B[0]], 1); s = np.array(S); FAM = {'rule today': np.arange(len(S)) == 0, 'kappa': (s[:, 1] == 'none') & (s[:, 3] == 'none'), 'extra': (s[:, 0] == '0.5') & (s[:, 3] == 'none'), 'total': (s[:, 0] == '0.5') & (s[:, 1] == 'none'), 'kappa and extra': s[:, 3] == 'none', 'kappa and total': s[:, 1] == 'none', 'all': np.ones(len(S), bool)}
C = {k: cv(v) for k, v in FAM.items()}
table('families.tsv', ('allowed', 'settings', 'right_cv', 'very_wrong_cv', *(f'{w}_{t}' for t in T for w in ('right', 'bad'))), [(k, FAM[k].sum(), *a.sum(0), *(x for t in T for x in a[test == t].sum(0))) for k, (a, c) in C.items()])
a, c = C['all']; table('folds.tsv', ('fold', 'chromosomes', 'haplotypes', 'kappa', 'extra_unit', 'extra', 'total_shape', 'total_sigma', 'right_cv', 'right_rule', 'bad_cv', 'bad_rule'), [(i + 1, ','.join(sorted(x for x in fold if fold[x] == i)), n[F == i].sum(), *S[c[i]], a[F == i, 0].sum(), base[F == i, 0].sum(), a[F == i, 1].sum(), base[F == i, 1].sum()) for i in range(10)])
table('tests.tsv', ('test', 'haplotypes', 'right_cv', 'right_rule', *(f'right_{p}' for p in PR), 'bad_cv', 'bad_rule', *(f'bad_{p}' for p in PR)), [(t, n[q].sum(), *(x[q, j].sum() for j in (0, 1) for x in (a, base, *P.values()))) for t in (*T, 'sum') for q in [np.ones(len(K), bool) if t == 'sum' else test == t]])
rows = [(t, r, n[i], a[i, 0], base[i, 0], *(P[p][i, 0] for p in PR), a[i, 1], base[i, 1]) for (t, r), i in at.items()]; rows.sort(key=lambda x: x[3] - x[4])
with open(f'{out}/regions.tsv', 'w') as o: print('test', 'region', 'haplotypes', 'right_cv', 'right_rule', *(f'right_{p}' for p in PR), 'bad_cv', 'bad_rule', sep='\t', file=o); [print(*x, sep='\t', file=o) for x in rows]
print('lost most'); [print(*x, sep='\t') for x in rows[:8]]; print('gained most'); [print(*x, sep='\t') for x in rows[:-13:-1]]
print('named'); [print(*x, sep='\t') for x in rows if x[1] in ('chr16_2532529_2682668', 'chr15_84069272_84428216', 'chr22_42122284_42152960', 'chr5_33974170_34186479') and x[0] in ('cmrg-hprc', 'cmrg-hgsvc', 'cmrg-new', 'sv-hprc', 'sv-hgsvc', 'sv-new')]
print('best settings of all'); [print(*S[i], R[i].sum(), B[i].sum()) for i in np.argsort(-W.sum(1), kind='stable')[:8]]
for t in T: L = Z[t]['length']; x, y = L[:, 2].astype(float), L[:, 3].astype(float); q = x > 0; print('length by the reads / true', t, q.sum(), 'of', len(q), 'percentiles 5 25 50 75 95', *np.round(np.percentile(x[q] / y[q], (5, 25, 50, 75, 95)), 3))
rng = np.random.default_rng(1); reg = sorted({r for _, r in K}); ix = np.array([reg.index(r) for _, r in K])   # one region is one unit, with all its tests
for k in ('kappa', 'extra', 'kappa and extra'):
    a, c = C[k]; d = a - base; u = np.stack([np.bincount(ix, d[:, j], len(reg)) for j in (0, 1)], 1); b = u[rng.integers(0, len(reg), (10000, len(reg)))].sum(1); ch = collections.Counter(S[x] for x in c)
    print(k, 'choices', dict(ch), 'right', d[:, 0].sum(), 'interval', *np.percentile(b[:, 0], (2.5, 97.5)), 'very wrong', d[:, 1].sum(), 'interval', *np.percentile(b[:, 1], (2.5, 97.5)), 'regions up', (u[:, 0] > 0).sum(), 'down', (u[:, 0] < 0).sum(), 'without the 5 best and 5 worst', np.sort(u[:, 0])[5:-5].sum())
    for g, r in (('PDPK1', 'chr16_2532529_2682668'), ('GOLGA6L4', 'chr15_84069272_84428216'), ('CYP2D6', 'chr22_42122284_42152960'), ('C1QTNF3', 'chr5_33974170_34186479')): print(' ', g, *(f'{t} {a[i, 0]} ({base[i, 0]}) of {n[i]}' for (t, x), i in at.items() if x == r and t not in ('cmrg-1X', 'cmrg-2X', 'cmrg-5X')), sep='\t')
    o = np.argsort(u[:, 0]); print('  down most', *(f'{reg[i]} {int(u[i, 0])}' for i in o[:5]), '| up most', *(f'{reg[i]} {int(u[i, 0])}' for i in o[::-1][:5]))
