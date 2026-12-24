#!/usr/bin/env python3
"""Accuracy of one benchmark (95-sv-run.sh score, or a partial score) from 07-score.py: haplotype QVs > 33 per method, on
sample-regions with exactly 2 true haplotypes, the same for every method: the methods that finished every region, and the published COSIGT and Locityper.
Usage: 99-sv-tables.py SCORE.tsv[,SCORE.tsv...] PUBLISHED.tsv.gz|- OUT.tsv   (one score file per tool: 103-score-run.sh)"""
import csv, gzip, sys
score, pub, out = sys.argv[1:4]
name = lambda m: {'cosigt.fair': 'cosigt'}.get(m) or (f"locityper-{m[4:].split('--')[0]}" if m.startswith('loc.') else None) or {'fastga': 'impg.fastga', 'wfmash': 'impg.wfmash'}.get(m.split('.')[-1] if m.startswith('graph.') else '') or ('impg.syng' if m.startswith('syng.') and m != 'syng.fair' else None)
q = lambda r, a, b: [None if v in ('NA', '', 'None', None) else float(v) for v in (r[a], r[b])]
by, truth, grc = {}, set(), {}
for r in (r for p in score.split(',') for r in csv.DictReader(open(p), delimiter='\t')):
    k = (r['sample'], r['region'])
    if r['status'].startswith(('truth_', 'no_cosigt_fasta')): continue
    m = name(r['method'])
    if m is None or r['method'] in ('graph.fair', 'graph.det'): continue
    truth.add(k)
    if r['status'].startswith('NO_CALL') and 'did not finish' in r['status']: by.setdefault((m, k), 'unfinished'); continue
    by[m, k] = q(r, 'QV_1', 'QV_2') if r['status'] == 'ok' else [None, None]
    grc[m, k] = r['status'] == 'ok' and any(r[p].startswith('grch38#') for p in ('pred_1', 'pred_2'))
if pub != '-':
    for r in csv.DictReader(gzip.open(pub, 'rt'), delimiter='\t'):
        for t in ('cosigt', 'locityper'): by[f'{t}.published', (r['sample'], r['region'])] = q(r, f'QV_1_{t}', f'QV_2_{t}')
run = ['cosigt', 'locityper-1.2.0', 'locityper-1.8.2', 'impg.fastga', 'impg.wfmash', 'impg.syng']; P = ['cosigt.published', 'locityper.published'] if pub != '-' else []
reg = sorted({k[1] for k in truth})
full = [m for m in run if all(by.get((m, k), 'unfinished') != 'unfinished' for k in truth)]
ms = P + full; ks = sorted(k for k in truth if all((m, k) in by for m in ms))
print(f'{len(truth)} sample-regions with 2 true haplotypes, {len(reg)} regions, {len(truth) - len(ks)} sample-regions dropped, absent from the published table; not finished: {[m for m in run if m not in full]}', file=sys.stderr)
with open(out, 'w') as o:
    o.write('method\tregions\tsample_regions\thaplotypes\tno_call\thigh_qv\thigh_qv_percent\tcalls_grch38\n')
    for m in ms:
        x = [by[m, k] for k in ks]; h = sum(v is not None and v > 33 for y in x for v in y)
        o.write(f"{m}\t{len({k[1] for k in ks})}\t{len(ks)}\t{2 * len(ks)}\t{sum(y == [None, None] for y in x)}\t{h}\t{100 * h / (2 * len(ks)):.2f}\t{sum(grc.get((m, k), False) for k in ks) if m in run else 'NA'}\n")
