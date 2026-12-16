#!/usr/bin/env python3
"""Accuracy tables of the rerun and full run (07-score.py output, FULL=1), as the COSIGT paper counts: every haplotype QV is one
call, high quality = QV > 33, only sample-regions with exactly 2 truth haplotypes, a NO_CALL is two calls that are not high
quality and has no QV (left out of the mean and median QV, counted in no_call). A sample-region is right when both QVs > 33.
Writes OUT.accuracy.tsv (method x depth x sample, plus 'all'), OUT.pairs.tsv (each impg method and cosigt.ours against the
published COSIGT calls, per depth: both right, only method, only COSIGT, neither), OUT.check.tsv (our rescoring of the
published calls against the published QVs, per depth).
Usage: 18-tables.py SCORE.tsv OUT_PREFIX"""
import collections, csv, statistics, sys
score, out = sys.argv[1:3]
rows = [r for r in csv.DictReader(open(score), delimiter='\t') if not r['status'].startswith('truth_') and r['status'] != 'no_cosigt_fasta']
depth = lambda s: s.split('_')[1] if '_' in s else '30X'
truth = lambda s: s.split('_')[0]
num = lambda q: float(q) if q not in ('NA', '', 'None') else None
hq = lambda q: num(q) is not None and num(q) > 33
cells = collections.defaultdict(list)   # (method, depth, sample) -> QVs (None = no call)
for r in rows:
    keys = [(r['method'], depth(r['sample']), truth(r['sample'])), (r['method'], depth(r['sample']), 'all')]
    if r['method'] == 'cosigt':
        keys += [('cosigt_published_QV', depth(r['sample']), truth(r['sample'])), ('cosigt_published_QV', depth(r['sample']), 'all')]
    for k in keys:
        src = ('QV_1_published_cosigt', 'QV_2_published_cosigt') if k[0] == 'cosigt_published_QV' else ('QV_1', 'QV_2')
        cells[k] += [num(r[c]) for c in src]
order = {'cosigt_published_QV': 0, 'cosigt': 1, 'cosigt.ours': 2, 'graph': 3, 'syng.default': 4}
with open(f'{out}.accuracy.tsv', 'w') as o:
    o.write('method\tdepth\tsample\thaplotype_qvs\thigh_qv\thigh_frac\tno_call_qvs\tmean_qv\tmedian_qv\n')
    for k in sorted(cells, key=lambda k: (k[1], order.get(k[0], 9), k[0], k[2] == 'all', k[2])):
        v = cells[k]; q = [x for x in v if x is not None]; h = sum(x > 33 for x in q)
        o.write(f"{k[0]}\t{k[1]}\t{k[2]}\t{len(v)}\t{h}\t{h / len(v):.4f}\t{len(v) - len(q)}\t{statistics.mean(q):.2f}\t{statistics.median(q):.2f}\n")
by = {(r['method'], r['sample'], r['region']): r for r in rows}
with open(f'{out}.pairs.tsv', 'w') as o:
    o.write('method\tdepth\tsample_regions\tboth_right\tonly_method\tonly_cosigt_published\tneither\n')
    for m in sorted({r['method'] for r in rows} - {'cosigt'}, key=lambda m: order.get(m, 9)):
        c = collections.defaultdict(collections.Counter)
        for (mm, s, reg), r in by.items():
            p = by.get(('cosigt', s, reg))
            if mm != m or p is None or p['QV_1_published_cosigt'] == 'NA': continue
            a = hq(r['QV_1']) and hq(r['QV_2']); b = hq(p['QV_1_published_cosigt']) and hq(p['QV_2_published_cosigt'])
            c[depth(s)][(a, b)] += 1
        for d in sorted(c):
            x = c[d]; o.write(f"{m}\t{d}\t{sum(x.values())}\t{x[(True, True)]}\t{x[(True, False)]}\t{x[(False, True)]}\t{x[(False, False)]}\n")
with open(f'{out}.check.tsv', 'w') as o:
    o.write('depth\tsample_regions\tequal_lt_0.001\tdiffer\tnot_scored\n')
    c = collections.defaultdict(collections.Counter)
    for r in rows:
        if r['method'] != 'cosigt': continue
        if r['status'] != 'ok': c[depth(r['sample'])]['not_scored'] += 1; continue
        a = sorted([float(r['QV_1']), float(r['QV_2'])]); b = sorted([float(r['QV_1_published_cosigt']), float(r['QV_2_published_cosigt'])])
        c[depth(r['sample'])]['equal' if max(abs(a[0] - b[0]), abs(a[1] - b[1])) < 0.001 else 'differ'] += 1
    for d in sorted(c): o.write(f"{d}\t{sum(c[d].values())}\t{c[d]['equal']}\t{c[d]['differ']}\t{c[d]['not_scored']}\n")
for f in ('accuracy', 'pairs', 'check'):
    print(open(f'{out}.{f}.tsv').read(), file=sys.stderr)
