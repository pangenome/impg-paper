#!/usr/bin/env python3
"""Ten-fold cross-validation of the constants of the rule on read pairs, over the grids of grid.py (FastGA graphs, 326 CMRG regions, 38 people, 1X, 2X, 5X, 30X).
A fold holds whole chromosomes. For every fold we take the constants with the most right haplotypes in the other nine, and count on the fold.
Usage: cv.py OUT_DIR   Out: folds.tsv, tests.tsv, and the known answer checked first (the final constants must give the stored counts of the rule)"""
import collections, glob, os, sys, numpy as np
G = '/moosefs/guarracino/impg-paper/genotype-above-2x'; sys.path.insert(0, f'{G}/scripts'); import harness as h
T = ('cmrg-1X', 'cmrg-2X', 'cmrg-5X', 'cmrg-hprc'); KNOWN = (23372, 23989, 24330, 24436); BAD = (169, 97, 48, 47); FINAL = ('2', '4', '0.4', '4', .01, .15, .5, .2, 1000)
C = sorted({os.path.basename(f)[:-4].split('.', 1)[1] for f in glob.glob(f'{G}/cv/out/*.npz')}); assert len(C) == 9, C
reg = h.regions(T[0]); S = []; R = []; B = []
for c in C:
    A = []; Z = []
    for t in T: z = np.load(f'{G}/cv/out/{t}.{c}.npz'); o = [list(z['regions']).index(r) for r in reg]; A.append(z['right'][:, o]); Z.append(z['bad'][:, o]); n = z['n'][o]; s = z['settings']
    R.append(np.stack(A, 2)); B.append(np.stack(Z, 2)); S += [(*c.split('_'), *map(float, x)) for x in s]
R, B = np.concatenate(R).astype(int), np.concatenate(B).astype(int); f = S.index(FINAL); print(len(S), 'settings', len(reg), 'regions', int(n.sum()), 'haplotypes per test')
print('known answer', R[f].sum(0), KNOWN, B[f].sum(0), BAD); assert tuple(R[f].sum(0)) == KNOWN and tuple(B[f].sum(0)) == BAD
P = {}
for p in h.PROG: P[p] = np.zeros((len(reg), 4), int); [np.add.at(P[p], (reg.index(k[1]), i), 0 if v is None else sum(x > 33 for x in v[2:])) for i, t in enumerate(T) for k, v in h.stored(t)[p].items()]
size = collections.Counter(r.split('_')[0] for r in reg); fold = {}; load = [0] * 10
for c, k in sorted(size.items(), key=lambda x: (-x[1], x[0])): i = load.index(min(load)); fold[c] = i; load[i] += k
F = np.array([fold[r.split('_')[0]] for r in reg]); W = R.sum(2); cv = np.zeros((len(reg), 4), int); cb = cv.copy()
half = h.part(T[0]); tune = np.array([half[r] == 'tune' for r in reg])
with open(f'{sys.argv[1]}/folds.tsv', 'w') as o:
    for g in (o, sys.stdout): print('fold', 'chromosomes', 'regions', 'haplotypes', 'mismatch', 'gap_open', 'gap_base', 'broken', 'eta', 'alpha', 'kappa', 'phi', 'close', 'right_cv', 'right_final_constants', 'right_best_on_the_fold', 'impg_cos', 'cosigt', 'locityper', sep='\t', file=g)
    for i in range(10):
        q = F == i; v = W[:, ~q].sum(1); b = np.flatnonzero(v == v.max())[0]; cv[q] = R[b][q]; cb[q] = B[b][q]
        for g in (o, sys.stdout): print(i + 1, ','.join(sorted(c for c in fold if fold[c] == i)), q.sum(), int(n[q].sum()) * 4, *S[b], W[b, q].sum(), W[f, q].sum(), W[:, q].sum(1).max(), *(P[p][q].sum() for p in ('fastga', 'cosigt', 'locityper')), sep='\t', file=g)
with open(f'{sys.argv[1]}/tests.tsv', 'w') as o:
    best = W.sum(1).argmax()
    for g in (o, sys.stdout):
        print('test', 'haplotypes', 'right_cv', 'right_final_constants', 'right_best_of_all', 'impg_cos', 'cosigt', 'locityper', 'very_wrong_cv', 'very_wrong_final', sep='\t', file=g)
        for i, t in enumerate(T): print(t, int(n.sum()), cv[:, i].sum(), R[f][:, i].sum(), R[best][:, i].sum(), *(P[p][:, i].sum() for p in ('fastga', 'cosigt', 'locityper')), cb[:, i].sum(), B[f][:, i].sum(), sep='\t', file=g)
t = W.sum(1); print('sum cv', cv.sum(), 'final', t[f], 'best of all', t[best], S[best], 'worst', t.min(), S[t.argmin()], 'median', np.median(t), 'settings above final', (t > t[f]).sum(), 'impg', P['fastga'].sum(), 'locityper', P['locityper'].sum(), 'settings under impg', (t <= P['fastga'].sum()).sum(), 'under locityper', (t <= P['locityper'].sum()).sum())
print('tune half: best', S[W[:, tune].sum(1).argmax()], W[:, tune].sum(1).max(), 'final', W[f, tune].sum(), '| on the other half: best of tune', W[W[:, tune].sum(1).argmax(), ~tune].sum(), 'final', W[f, ~tune].sum())
