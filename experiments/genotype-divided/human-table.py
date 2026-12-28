#!/usr/bin/env python3
"""Haplotypes with a QV above 33 per test and version, from the tables of human-count.py. Usage: human-table.py COUNT_DIR; writes COUNT_DIR/summary.tsv
final = the branch of the pull request before it wrote every contig, contigs = every contig written, limN = contigs, and a divided haplotype that misses more than N bases between two contigs is no candidate. maskN = limN, and the nodes of the dropped haplotype are masked."""
import csv, sys
D = sys.argv[1]; L = [f'lim{n}' for n in (4000, 2000, 1000, 500, 100, 0)]; L.append('mask2000'); V = ['final', 'contigs', *L, 'cosigt', 'locityper']; T = ['cmrg-1X', 'cmrg-2X', 'cmrg-5X', 'cmrg-hprc', 'cmrg-hgsvc', 'cmrg-new', 'sv-hprc', 'sv-hgsvc', 'sv-new']
high = lambda r: sum(x != 'NA' and float(x) > 33 for x in (r['QV_1'], r['QV_2'])); norm = lambda r: sorted(r['call'].split(',')); X = {}; rows = []
for t in T:
    R = {(r['program'], r['sample'], r['region']): r for r in csv.DictReader(open(f'{D}/{t}.tsv'), delimiter='\t')}; K = sorted({k[1:] for k in R}); X[t] = R, K; rows.append((t, len({k[1] for k in K}), 2 * len(K), *(sum(high(R[v, *k]) for k in K) for v in V)))
rows.append(('all', *(sum(r[i] for r in rows) for i in range(1, len(rows[0])))))
with open(f'{D}/summary.tsv', 'w') as f: print('test', 'regions', 'haplotypes', *V, sep='\t', file=f); [print(*r, sep='\t', file=f) for r in rows]
print(open(f'{D}/summary.tsv').read())
with open(f'{D}/changed.tsv', 'w') as f:
    print('test', 'sample', 'region', *(f'{v}_{c}' for v in V for c in ('QV_1', 'QV_2')), *(f'{v}_call' for v in V[:-2]), sep='\t', file=f)
    for t, (R, K) in X.items():
        for k in K:
            if len({tuple(norm(R[v, *k])) for v in V[:-2]}) > 1: print(t, *k, *(R[v, *k][c] for v in V for c in ('QV_1', 'QV_2')), *(R[v, *k]['call'] for v in V[:-2]), sep='\t', file=f)
for v, o in [('contigs', 'final'), *((l, 'contigs') for l in L)]:
    n = [0, 0, 0, 0, 0]
    for R, K in X.values():
        for k in K: a, b = high(R[o, *k]), high(R[v, *k]); n[0] += norm(R[o, *k]) != norm(R[v, *k]); n[1] += max(b - a, 0); n[2] += max(a - b, 0); n[3] += ';' in R[v, *k]['call']; n[4] += high(R[v, *k]) * (';' in R[v, *k]['call'])
    print(f'{v} against {o}: other call {n[0]}, right haplotypes won {n[1]}, lost {n[2]}, calls with a divided haplotype {n[3]}, right haplotypes in them {n[4]}')
