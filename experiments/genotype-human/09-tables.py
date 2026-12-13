#!/usr/bin/env python3
"""Summaries of 07-score.py output, as the COSIGT paper counts them (plot/src/fig2_main/panel_b.r): every haplotype QV
(QV_1 and QV_2 of each scored sample-region row) is one call; high quality is QV > 33. Only rows where the sample has
exactly two truth haplotypes are counted (COSIGT benchmark rule). A NO_CALL row counts as two calls that are not high
quality. Writes:
  OUT.per_sample.tsv  method, sample, calls, high, fraction
  OUT.check.tsv       our rescoring of the published COSIGT calls against the published QVs
  OUT.pairs.tsv       per sample-region: graph and syng.old QV vs COSIGT published, both QVs, and who is high quality
Usage: 09-tables.py SCORE.tsv OUT_PREFIX"""
import sys, collections
rows = [l.rstrip('\n').split('\t') for l in open(sys.argv[1])]
h = rows[0]; rows = [dict(zip(h, x)) for x in rows[1:]]; out = sys.argv[2]
def high(q): return q not in ('NA', 'None', '') and float(q) > 33
counted = [x for x in rows if not x['status'].startswith('truth_') and x['status'] != 'no_cosigt_fasta']
n = collections.Counter(); k = collections.Counter()
for x in counted:
    for q in (x['QV_1'], x['QV_2']):
        for key in ((x['method'], x['sample']), (x['method'], 'all')):
            n[key] += 1; k[key] += high(q)
pub_n = collections.Counter(); pub_k = collections.Counter()
for x in rows:
    if x['method'] == 'cosigt' and x['QV_1_published_cosigt'] != 'NA':
        for q in (x['QV_1_published_cosigt'], x['QV_2_published_cosigt']):
            for key in (x['sample'], 'all'): pub_n[key] += 1; pub_k[key] += high(q)
with open(f'{out}.per_sample.tsv', 'w') as o:
    o.write('method\tsample\tcalls\thigh_QV_gt_33\tfraction\n')
    for s in sorted(pub_n): o.write(f'cosigt_published_QV\t{s}\t{pub_n[s]}\t{pub_k[s]}\t{pub_k[s] / pub_n[s]:.4f}\n')
    for (m, s) in sorted(n): o.write(f'{m}\t{s}\t{n[m, s]}\t{k[m, s]}\t{k[m, s] / n[m, s]:.4f}\n')
c = collections.Counter(); diffs = []
with open(f'{out}.check.tsv', 'w') as o:
    o.write('sample\tregion\tstatus\tQV_1\tQV_2\tQV_1_published\tQV_2_published\tmax_abs_diff\n')
    for x in rows:
        if x['method'] != 'cosigt': continue
        d = 'NA'
        if x['status'] == 'ok':
            # compared as unordered pairs: the published table can list the two QVs in the other order (HG00438 CYB5R3)
            a = sorted([float(x['QV_1']), float(x['QV_2'])]); b = sorted([float(x['QV_1_published_cosigt']), float(x['QV_2_published_cosigt'])])
            d = max(abs(a[0] - b[0]), abs(a[1] - b[1]))
            c['ok_equal' if d < 0.001 else 'ok_differs'] += 1; d = f'{d:.4f}'
        else: c[x['status'].split(':')[0]] += 1
        o.write('\t'.join([x['sample'], x['region'], x['status'], x['QV_1'], x['QV_2'], x['QV_1_published_cosigt'], x['QV_2_published_cosigt'], d]) + '\n')
by = {(x['method'], x['sample'], x['region']): x for x in rows}
with open(f'{out}.pairs.tsv', 'w') as o:
    o.write('method\tsample\tregion\tgene\tstatus\tpred_1\tpred_2\ttrue_1\ttrue_2\tQV_1\tQV_2\tcosigt_pred_1\tcosigt_pred_2\tcosigt_QV_1\tcosigt_QV_2\timpg_high\tcosigt_high\n')
    for x in counted:
        if x['method'] == 'cosigt': continue
        p = by.get(('cosigt', x['sample'], x['region']))
        if p is None or p['QV_1_published_cosigt'] == 'NA': continue
        ih = sum(high(q) for q in (x['QV_1'], x['QV_2'])); ch = sum(high(q) for q in (p['QV_1_published_cosigt'], p['QV_2_published_cosigt']))
        o.write('\t'.join([x['method'], x['sample'], x['region'], x['gene'], x['status'], x['pred_1'], x['pred_2'], x['true_1'], x['true_2'], x['QV_1'], x['QV_2'],
                           p['pred_1'], p['pred_2'], p['QV_1_published_cosigt'], p['QV_2_published_cosigt'], str(ih), str(ch)]) + '\n')
print('published COSIGT calls rescored:', dict(c), file=sys.stderr)
for line in open(f'{out}.per_sample.tsv'): print(line, end='', file=sys.stderr)
