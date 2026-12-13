"""One row per POA setting of one chromosome: graph size and smoothing time (graph.tsv), gap pairs among impg-only
indels (04-classify.sh impg_only.counts.tsv), strict impg indels, precision and recall against minimap2 (level ti of
strict.tsv), missing calls per haplotype (hapcounts), and whether the setting meets the README rule.
Usage: table.py CHRDIR SETTING... > table.tsv   (CHRDIR has one directory per setting, commas as underscores)"""
import sys, os

TODAY = {'indel_recall': 0.6705, 'snv_recall': 0.7490, 'indel_precision': 0.7970}
d = sys.argv[1]
cols = ['scores', 'graph_bp', 'nodes', 'smoothing_s', 'graph_wall_s', 'threads', 'gap_pairs', 'strict_indels_impg',
        'ti_indel_precision', 'ti_indel_recall', 'ti_snv_precision', 'ti_snv_recall',
        'missing_CR85', 'missing_IFO1802', 'missing_ZP591', 'missing_other_mean', 'meets_rule']
print('\t'.join(cols))
for s in sys.argv[2:]:
    p = os.path.join(d, s.replace(',', '_'))
    g = dict(zip(*[l.rstrip('\n').split('\t') for l in open(os.path.join(p, 'graph.tsv'))]))
    r = {'scores': s, 'graph_bp': g['bp'], 'nodes': g['nodes'], 'smoothing_s': g['smoothing_s'],
         'graph_wall_s': g['graph_wall_s'], 'threads': g['threads']}
    gp = [l.rstrip('\n').split('\t') for l in open(os.path.join(p, 'strict/cls/impg_only.counts.tsv'))
          if l.startswith('not in minimap2: gap pair')]
    assert len(gp) == 1, (p, gp)
    r['gap_pairs'] = gp[0][-1]
    for l in open(os.path.join(p, 'strict/strict.tsv')):
        f = l.rstrip('\n').split('\t')
        if f[0] == 'strict' and f[1] == 'indel': r['strict_indels_impg'] = f[2]
        if f[0] == 'ti' and f[1] in ('indel', 'snv'):
            r[f'ti_{f[1]}_precision'], r[f'ti_{f[1]}_recall'] = f[6], f[7]
    miss = {}
    for l in open(os.path.join(p, 'strict/hap/impg.hapcounts.tsv')):
        f = l.rstrip('\n').split('\t')
        if f[0] != 'haplotype': miss[f[0].split('#')[0] + '#' + f[0].split('#')[1]] = int(f[3])
    for h in ('CR85', 'IFO1802', 'ZP591'): r[f'missing_{h}'] = str(miss[h + '#0'])
    other = [v for k, v in miss.items() if k.split('#')[0] not in ('CR85', 'IFO1802', 'ZP591', 'S288C')]
    r['missing_other_mean'] = f'{sum(other) / len(other):.0f}'
    ok = (float(r['ti_indel_recall']) >= TODAY['indel_recall'] and float(r['ti_snv_recall']) >= TODAY['snv_recall']
          and float(r['ti_indel_precision']) >= TODAY['indel_precision'])
    r['meets_rule'] = 'yes' if ok else 'no'
    missing = [c for c in cols if c not in r]
    assert not missing, (p, missing)
    print('\t'.join(r[c] for c in cols))
