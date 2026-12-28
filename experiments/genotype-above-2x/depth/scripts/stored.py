#!/usr/bin/env python3
"""Right haplotypes of the stored programs, and of Locityper with one signal, on the tune and the hold regions. Out: stdout, one row per program."""
import csv, sys, ev
csv.field_size_limit(10**9); H = ev.harness; P = H.part('cmrg-hprc'); print('program', 'part', *(ev.LAB[t] for t in ev.CMRG), 'haplotypes', sep='\t')
def signal(t, k):
    T = H.truth(t); o = {}
    for r in csv.DictReader(open(f'{ev.D}/in/{t}.loc.skew{k}.score.tsv'), delimiter='\t'):
        if r['method'].startswith('loc.skew') and not r['status'].startswith('truth_') and (r['sample'], r['region']) in T: o[r['sample'], r['region']] = (0, 0, float(r['QV_1']), float(r['QV_2'])) if r['status'] == 'ok' else None
    assert len(o) == len(T), (t, k, len(o), len(T)); return o
C = {t: H.stored(t) | {'locityper alignments only': signal(t, '-0.999'), 'locityper depth only': signal(t, '0.999')} for t in ev.CMRG}
for p in C['cmrg-hprc']:
    for part in ('tune', 'hold', 'all'):
        v = [[k for k in C[t][p] if part in ('all', P[k[1]])] for t in ev.CMRG]; print(p, part, *(sum(sum(x > 33 for x in C[t][p][k][2:]) if C[t][p][k] else 0 for k in K) for t, K in zip(ev.CMRG, v)), 2 * len(v[0]), sep='\t')
