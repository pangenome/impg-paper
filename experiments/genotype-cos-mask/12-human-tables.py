#!/usr/bin/env python3
"""Tables of the human holdout (09-score-human.py output). Unit = one haplotype QV, high quality = QV > 33 (COSIGT
paper); a sample-region is right when both QVs are > 33. Fair regions = the regions where COSIGT's mask keeps at least
one separating node (genotype-human tables/mask_check.tsv, separating_nodes_kept > 0).
Usage: 12-human-tables.py SCORE.tsv MASK_CHECK.tsv STEPS.tsv OUT_PREFIX
Writes OUT_PREFIX.per_sample.tsv (method x sample x region set: haplotype QVs, high, fraction), OUT_PREFIX.pairs.tsv
(graph.mask against each other method: both right / only graph.mask / only other / neither), OUT_PREFIX.time.tsv."""
import collections, csv, sys
score, mc, steps, out = sys.argv[1:5]
rows = [r for r in csv.DictReader(open(score), delimiter='\t')]
fair = {r['region'] for r in csv.DictReader(open(mc), delimiter='\t') if int(r['separating_nodes_kept']) > 0}
hq = lambda x: x not in ('NA', '') and float(x) > 33
M = ['cosigt', 'graph.cosigt', 'graph', 'graph.base', 'graph.mask']
cell = {(r['method'], r['sample'], r['region']): r for r in rows if not r['status'].startswith('truth_')}
samples = sorted({k[1] for k in cell}); regions = sorted({k[2] for k in cell})
with open(f'{out}.per_sample.tsv', 'w') as o:
    o.write('method\tsample\tregions\thaplotype_qvs\thigh_qv\thigh_frac\tno_call\n')
    for m in M:
        for sub, keep in (('all', set(regions)), ('fair_212', fair)):
            for s in samples + ['all']:
                c = [cell[(m, x, r)] for x in (samples if s == 'all' else [s]) for r in regions if r in keep and (m, x, r) in cell]
                n = 2 * len(c); h = sum(hq(x['QV_1']) + hq(x['QV_2']) for x in c)
                o.write(f"{m}\t{s}\t{sub}\t{n}\t{h}\t{h / n:.4f}\t{sum(x['status'].startswith('NO_CALL') for x in c)}\n")
right = lambda m, s, r: (m, s, r) in cell and hq(cell[(m, s, r)]['QV_1']) and hq(cell[(m, s, r)]['QV_2'])
with open(f'{out}.pairs.tsv', 'w') as o:
    o.write('method_a\tmethod_b\tregions\tboth_right\tonly_a\tonly_b\tneither\n')
    for a, b in (('graph.mask', 'graph.base'), ('graph.mask', 'cosigt'), ('graph.mask', 'graph.cosigt'), ('graph.base', 'graph')):
        for sub, keep in (('all', set(regions)), ('fair_212', fair)):
            c = collections.Counter((right(a, s, r), right(b, s, r)) for s in samples for r in regions if r in keep and (a, s, r) in cell)
            o.write(f"{a}\t{b}\t{sub}\t{c[(1, 1)]}\t{c[(1, 0)]}\t{c[(0, 1)]}\t{c[(0, 0)]}\n")
t = collections.defaultdict(list)
for l in open(steps):
    r, n, rc, wall, rss = l.rstrip('\n').split('\t')
    if rc != '0': raise SystemExit(f'{r} {n}: rc {rc}')
    t[n.split('.', 1)[-1] if '.' in n else n].append((float(wall), int(rss)))
with open(f'{out}.time.tsv', 'w') as o:
    o.write('step\truns\tsum_wall_s\tmedian_wall_s\tmax_wall_s\tmax_rss_kib\n')
    for k, v in sorted(t.items()):
        w = sorted(x[0] for x in v); o.write(f"{k}\t{len(v)}\t{sum(w):.1f}\t{w[len(w) // 2]:.2f}\t{w[-1]:.2f}\t{max(x[1] for x in v)}\n")
