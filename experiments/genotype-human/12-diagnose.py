#!/usr/bin/env python3
"""Discordant sample-regions between impg and COSIGT and where the impg chain fails.
A sample-region is right when both haplotype QVs are > 33 (COSIGT's high-quality threshold), wrong otherwise (a no-call
is wrong). Groups, for each impg method (graph, syng.old, syng.default) against COSIGT's published calls:
  impg_wrong_cosigt_right and cosigt_wrong_impg_right.
  select SCORE.tsv OUT.list   writes the sample-regions of both groups (union over methods) for 11-diagnose.sh
  summarize SCORE.tsv PREFIX  reads diag/REGION/SAMPLE/ and writes PREFIX.diag.tsv (one row per method, group,
                              sample-region) and PREFIX.diag_summary.tsv (counts per method, group, failing step)
Failing step, from the full pair ranking of the method on the same evidence (11-diagnose.sh):
  region extraction: a truth haplotype is not a candidate of the method;
  read-to-graph alignment: no read aligned (graph: no GAF record; SYNG: the region has no pair);
  graph: the truth pair and the called pair have the same score (the evidence cannot separate them);
  coverage: the called pair scores higher than the truth pair (the node or syncmer coverage fits a wrong pair better);
  candidate choice: the truth pair scores higher than the called pair but was not called.
Read recruitment is the same for all methods (COSIGT's own recruited reads), so it cannot separate them.
For cosigt_wrong_impg_right the same columns describe the impg ranking, plus the rank of COSIGT's published pair in it."""
import collections, os, sys
W = '/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-human'
M = ('graph', 'syng.old', 'syng.default')
mode, score = sys.argv[1], sys.argv[2]
rows = [l.rstrip('\n').split('\t') for l in open(score)]; h = rows[0]; rows = [dict(zip(h, r)) for r in rows[1:]]
def right(x): return x['status'] == 'ok' and float(x['QV_1']) > 33 and float(x['QV_2']) > 33
by = {(x['method'], x['sample'], x['region']): x for x in rows}
groups = []
for (m, s, r), x in by.items():
    if m not in M: continue
    c = by[('cosigt', s, r)]
    if c['status'] != 'ok': continue   # no truth or no published call: not scored
    if x['status'].startswith('truth_') or x['status'] == 'no_cosigt_fasta': continue
    if not right(x) and right(c): groups.append((m, 'impg_wrong_cosigt_right', s, r))
    if right(x) and not right(c): groups.append((m, 'cosigt_wrong_impg_right', s, r))
if mode == 'select':
    sel = sorted({(s, r) for _, _, s, r in groups}, key=lambda t: (t[1], t[0]))
    with open(sys.argv[3], 'w') as o:
        for s, r in sel: o.write('\t'.join(r.split('_') + [s]) + '\n')
    print(f'{len(groups)} method-group rows, {len(sel)} sample-regions to diagnose', file=sys.stderr); sys.exit(0)
def ranking(p, hap_col):
    """list of (frozenset of the two haplotype names without interval, score); haplotype names = contig names"""
    out, hdr = [], None
    for l in open(p):
        x = l.rstrip('\n').split('\t')
        if x[0] == '#rank': hdr = ['rank'] + x[1:]; continue
        if l.startswith('#') or hdr is None: continue
        y = dict(zip(hdr, x)); hs = [v.split(':')[0] for v in y[hap_col].split(',')]
        out.append((tuple(sorted(hs)), float(y['similarity'])))
    return out
def contig(n): return n.split(':')[0]
out = []
for m, g, s, r in sorted(groups):
    d = f'{W}/diag/{r}/{s}'; x = by[(m, s, r)]; c = by[('cosigt', s, r)]
    f = f'{d}/graph.all.tsv' if m == 'graph' else f'{d}/{m}.all.tsv'
    if not os.path.exists(f'{d}/counts.tsv') or not os.path.exists(f): raise SystemExit(f'{r} {s}: diagnosis missing ({f})')
    cnt = dict(zip(*[l.rstrip('\n').split('\t') for l in open(f'{d}/counts.tsv')]))
    rk = ranking(f, 'haplotypes')
    truth = tuple(sorted(contig(v) for v in (x['true_1'], x['true_2'])))
    called = tuple(sorted(contig(v) for v in (x['pred_1'], x['pred_2']))) if x['status'] == 'ok' else None
    pubc = tuple(sorted(contig(v) for v in (c['pred_1'], c['pred_2'])))
    cands = {h for pair, _ in rk for h in pair}
    pos = {pair: (i + 1, sc) for i, (pair, sc) in reversed(list(enumerate(rk)))}
    t = pos.get(truth); k = pos.get(called) if called else None; pc = pos.get(pubc)
    if m == 'graph' and int(cnt['gaf_records']) == 0 or not rk: step = 'read-to-graph alignment'
    elif not set(truth) <= cands: step = 'region extraction'
    elif g == 'cosigt_wrong_impg_right': step = 'NA (impg right)'
    elif called is None: step = 'candidate choice (no call)'
    elif t[1] == k[1]: step = 'graph'
    elif t[1] < k[1]: step = 'coverage'
    else: step = 'candidate choice'
    out.append([m, g, s, r, x['gene'], step, cnt['reads'], cnt['primary_aligned'], cnt['gaf_records'], str(len(rk)),
                str(t[0]) if t else 'NA', f'{t[1]:.6f}' if t else 'NA', ','.join(called) if called else 'NA', f'{k[1]:.6f}' if k else 'NA',
                x['QV_1'], x['QV_2'], ','.join(pubc), str(pc[0]) if pc else 'NA', f'{pc[1]:.6f}' if pc else 'NA', c['QV_1'], c['QV_2']])
cols = ['method', 'group', 'sample', 'region', 'gene', 'failing_step', 'reads', 'reads_aligned_graph', 'gaf_records_graph', 'pairs_ranked',
        'truth_rank', 'truth_score', 'called_pair', 'called_score', 'QV_1', 'QV_2', 'cosigt_pair', 'cosigt_pair_rank', 'cosigt_pair_score', 'cosigt_QV_1', 'cosigt_QV_2']
with open(f'{sys.argv[3]}.diag.tsv', 'w') as o:
    o.write('\t'.join(cols) + '\n')
    for x in out: o.write('\t'.join(x) + '\n')
cnt = collections.Counter((x[0], x[1], x[5]) for x in out)
with open(f'{sys.argv[3]}.diag_summary.tsv', 'w') as o:
    o.write('method\tgroup\tfailing_step\tsample_regions\n')
    for k in sorted(cnt): o.write('\t'.join(k) + f'\t{cnt[k]}\n')
print(f'{len(out)} rows', file=sys.stderr)
