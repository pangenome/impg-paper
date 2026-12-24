#!/usr/bin/env python3
"""Accuracy of one benchmark (95-sv-run.sh score, or a partial score) from 07-score.py: haplotype QVs > 33 per method, on
sample-regions with exactly 2 true haplotypes. Two blocks: (1) every region: the methods that finished all of them, and the published COSIGT and Locityper;
(2) the regions that every method has finished for every sample. Same sample-regions for every method of a block.
Usage: 99-sv-tables.py SCORE.tsv[,SCORE.tsv...] PUBLISHED.tsv.gz|- OUT.tsv   (one score file per tool: 103-score-run.sh)"""
import csv, gzip, sys
score, pub, out = sys.argv[1:4]
name = lambda m: {'cosigt.fair': 'cosigt'}.get(m) or {'fastga': 'impg.fastga', 'wfmash': 'impg.wfmash'}.get(m.split('.')[-1] if m.startswith('graph.') else '') or ('impg.syng' if m.startswith('syng.') and m != 'syng.fair' else None)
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
run = ['cosigt', 'impg.fastga', 'impg.wfmash', 'impg.syng']; P = ['cosigt.published', 'locityper.published'] if pub != '-' else []
bad = {k[1] for k in truth for m in run if by.get((m, k), 'unfinished') == 'unfinished'}
reg = sorted({k[1] for k in truth})
full = [m for m in run if all(by.get((m, k), 'unfinished') != 'unfinished' for k in truth)]
print(f'{len(truth)} sample-regions with 2 true haplotypes, {len(reg)} regions, {len(reg) - len(bad)} finished by all of {run}', file=sys.stderr)
with open(out, 'w') as o:
    o.write('block\tmethod\tregions\tsample_regions\thaplotypes\tno_call\thigh_qv\thigh_qv_percent\tcalls_grch38\n')
    for b, ms, keep in (('all_regions', P + full, lambda k: True), ('finished_by_all', P + run, lambda k: k[1] not in bad)):
        ks = sorted(k for k in truth if keep(k) and all((m, k) in by for m in ms))
        print(f'{b}: {sum(keep(k) for k in truth) - len(ks)} sample-regions dropped, absent from the published table', file=sys.stderr)
        for m in ms:
            x = [by[m, k] for k in ks]; h = sum(v is not None and v > 33 for y in x for v in y)
            o.write(f"{b}\t{m}\t{len({k[1] for k in ks})}\t{len(ks)}\t{2 * len(ks)}\t{sum(y == [None, None] for y in x)}\t{h}\t{100 * h / (2 * len(ks)) if ks else float('nan'):.2f}\t{sum(grc.get((m, k), False) for k in ks) if m in run else 'NA'}\n")
