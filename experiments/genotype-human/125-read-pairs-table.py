#!/usr/bin/env python3
"""Rows of tests.accuracy.tsv for impg 80a4638 with --score read-pairs, from the score files of 124-read-pairs.sh. First the same count on the score files of impg.fastga and impg.wfmash that are in tests.accuracy.tsv: another number than there stops the script.
Usage: ssh lambda01 python3 -I - < 125-read-pairs-table.py > tables/tests.read-pairs.tsv   (tests.accuracy.tsv in rescore/new/k75)"""
import csv, os, statistics as st, sys
from concurrent.futures import ProcessPoolExecutor
D = '/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/'; V = '80a4638'; REL = {'cmrg-new': {'HG01891', 'HG03453'}, 'sv-new': {'HG00731', 'HG00732', 'HG01890', 'HG03452'}}
N = {'cmrg-1X': 38, 'cmrg-2X': 38, 'cmrg-5X': 38, 'cmrg-hprc': 38, 'cmrg-hgsvc': 63, 'cmrg-new': 34, 'sv-hprc': 38, 'sv-hgsvc': 63, 'sv-new': 57}
def old(t, a): return D + ({'cmrg-hprc': 'r38.score.tsv', 'sv-hgsvc': 'sv.complete.score.tsv'}.get(t) or f'{t if t.count("-hgsvc") or t == "sv-hprc" else "new/" + t}.{a}.score.tsv')
def row(job):
    t, a, new = job; q = {}; B = {}
    for r in csv.DictReader(open(f'{D}new/k75/{t}.{a}.score.tsv' if new else old(t, a)), delimiter='\t'):
        if not (r['method'].startswith('graph.') and r['method'].endswith('.' + a) and r['method'].count('.') == 2) or r['status'].startswith('truth_') or r['status'] == 'not_in_published_table' or r['sample'] in REL.get(t, ()): continue
        if r['status'] != 'ok' and not r['status'].startswith('NO_CALL'): raise SystemExit(f'{t} {a}: {r["status"]}')
        k = r['sample'], r['region']; assert k not in q, (t, a, k); q[k] = (float(r['QV_1']), float(r['QV_2'])) if r['status'] == 'ok' else None
    if t in REL:
        for r in csv.DictReader(open(f'{D}new/{t}.best.tsv'), delimiter='\t'):
            if r['status'] == 'ok': B.setdefault((r['sample'], r['region']), []).append(float(r['QV_best']))
    n = len(q); v = [x for y in q.values() if y for x in y]; c = lambda V, L: [sum(a < x <= b for x in V) for a, b in zip(L, L[1:])]; lo, mid, near, hi = c(v, (-1e9, 17, 23, 33, 1e9)); assert len({s for s, _ in q}) == N[t]
    o = dict(test=t, people=N[t], method=f'impg.{a}' + f'.{V}' * new, sample_regions=n, haplotypes=2 * n, no_call=sum(y is None for y in q.values()), high_qv=hi, high_qv_percent=f'{50 * hi / n:.2f}', qv_to_17=lo, qv_17_23=mid, qv_23_33=near)
    if B:
        f = c([round(sum(y or (0,)) / sum(B[k]), 2) for k, y in q.items()], (-1e9, .2, .4, .6, .8, 1e9)); o.update(zip(('qvfrac_to_0.2', 'qvfrac_0.2_0.4', 'qvfrac_0.4_0.6', 'qvfrac_0.6_0.8', 'qvfrac_over_0.8'), f))
        o.update({'best_high_qv': sum(x > 33 for k in q for x in B[k]), 'qvfrac_percent': f'{100 * f[4] / n:.2f}', 'median_qv_lost': f'{st.median((sum(B[k]) - sum(y)) / 2 for k, y in q.items() if y):.3f}'})
    return o
A = list(csv.DictReader(open(D + 'new/k75/tests.accuracy.tsv'), delimiter='\t')); K = {(r['test'], r['people'], r['method']): r for r in A}; bad = 0
T = [t for t in N if all(os.path.exists(f'{D}new/k75/{t}.{a}.done') for a in ('fastga', 'wfmash'))]; J = [(t, a, new) for new in (False, True) for t in T for a in ('fastga', 'wfmash')]
with ProcessPoolExecutor(12) as ex: R = list(ex.map(row, J))
for (t, a, new), r in zip(J, R):
    k = K[t, str(N[t]), f'impg.{a}']
    if new: assert r['sample_regions'] == int(k['sample_regions']), (t, a); continue
    d = {x: (k[x], str(y)) for x, y in r.items() if k[x] != str(y)}; bad += bool(d); print(t, a, 'known answer', d or 'same', file=sys.stderr)
if bad: raise SystemExit(f'{bad} known answers differ')
print(*A[0], sep='\t'); [print(*(r.get(x, 'NA') for x in A[0]), sep='\t') for (_, _, new), r in zip(J, R) if new]; print(f'{len(T)} of 9 tests', file=sys.stderr)
