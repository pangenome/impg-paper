#!/usr/bin/env python3
"""Why the rule spoils a person-region: score of the called pair minus score of the pair of impg today, split in the part of the reads and the part of the length. After the holdout look, nothing is chosen here.
Usage: why.py PROCESSES OUT.tsv TEST=INPUT=CALLS.tsv[=REGION] ...   the regions with at least 3 right haplotypes fewer than impg today, or REGION. Set scripts/final on the path"""
import csv, os, sys, tempfile
from concurrent.futures import ProcessPoolExecutor
H = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [f'{H}/final', H]; import numpy as np, rule as u, count as c
P = {'impgd': 'fastga', 'impgw': 'wfmash', 'syng': 'syng'}
def region(a):
    t, inp, r, bad = a; o = []
    with tempfile.TemporaryDirectory(prefix='above2x.rule.why.', dir='/dev/shm') as tmp: s = u.Input(inp, t, r, tmp)
    names = {n: i for i, n in enumerate(s.names)}; m = c.h.mat(c.h.SET[t], r); by = {}
    for i, n in enumerate(s.names):
        x = m.ix(n)
        if x is not None: by.setdefault(m.names[x], i)
    for p, new, old, q, q0 in bad:
        i, j = (names[x] for x in new); k, l = ((names[x] if x in names else by.get(x)) for x in old)
        if k is None or l is None: o.append((t, inp, r, p, 'today not among the candidates') + ('',) * 13); continue
        A = s.score(p)[0]; K = u.KAPPA; u.KAPPA = 0.; B = s.score(p)[0]; u.KAPPA = K; cos, one = s.cosine(p)
        if A is None: o.append((t, inp, r, p, 'no reads') + ('',) * 13); continue
        x = s.X[s.people.index(p)]; depth = (x[s.core] * s.len[s.core]).sum() / s.len[s.core].sum() if s.core.any() else 0
        o.append((t, inp, r, p, 'ok', s.n, f'{depth:.1f}', *(f'{v:.1f}' for v in (A[i, j] - A[k, l], B[i, j] - B[k, l], (A - B)[i, j] - (A - B)[k, l])), int(s.L[i] + s.L[j]), int(s.L[k] + s.L[l]), f'{cos[i, j]:.5f}', f'{cos[k, l]:.5f}', *(f'{v:.1f}' for v in (*q, *q0))))
    return o
if __name__ == '__main__':
    J = []
    for a in sys.argv[3:]:
        t, inp, f, *g = a.split('='); D = {(x['sample'], x['region']): (x['name_1'], x['name_2']) for x in csv.DictReader(open(f), delimiter='\t')}; T = c.h.truth(t); S = c.stored(t)[P[inp]]; F = f'{c.F5}/{t}.syng.score.tsv'; N = {(x['sample'], x['region']): (x['pred_1'], x['pred_2']) for x in csv.DictReader(open(F), delimiter='\t') if x['status'] == 'ok'} if inp == 'syng' and os.path.exists(F) else c.h.stored(t)[P[inp]]; q, _ = c.score(t, {k: D[k] for k in T}); R = {}
        for k in T: R.setdefault(k[1], []).append(k)
        for r, ks in R.items():
            if (g and r not in g) or (not g and sum(c.hi(q[k]) - c.hi(S.get(k)) for k in ks) > -3): continue
            bad = [(k[0], D[k], N[k][:2], q[k], S[k]) for k in ks if S.get(k) and N.get(k) and c.hi(q[k]) < c.hi(S[k])]; J += [(t, inp, r, bad)] * bool(bad)
    print(len(J), 'regions,', sum(len(x[3]) for x in J), 'person-regions', flush=True)
    with ProcessPoolExecutor(int(sys.argv[1])) as ex, open(sys.argv[2], 'w') as o:
        print('test', 'input', 'region', 'sample', 'state', 'read_pairs', 'depth', 'score_new_minus_today', 'of_reads', 'of_length', 'bases_new', 'bases_today', 'cosine_new', 'cosine_today', 'QV_1', 'QV_2', 'QV_1_today', 'QV_2_today', sep='\t', file=o)
        for v in ex.map(region, J): [print(*x, sep='\t', file=o) for x in v]; o.flush()
    print('end', flush=True)
