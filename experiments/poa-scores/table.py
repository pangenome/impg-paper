"""One row per POA setting of one chromosome: graph size and smoothing time (graph.tsv), gap pairs among impg-only
indels (04-classify.sh impg_only.counts.tsv), strict impg indels, precision and recall against minimap2 (level ti of
strict.tsv), missing calls per haplotype (hapcounts), and whether the setting meets the README rule.
The rule thresholds are the indel recall, SNV recall and indel precision of 5,4,6,2,24,1 (today's), which must be listed.
Usage: [SUB=povu-REV] table.py CHRDIR SETTING... > table.tsv   (CHRDIR has one directory per setting, commas as
underscores; with SUB the VCF-stage outputs come from SETTING/SUB, the graph from SETTING)"""
import sys, os

SUB = os.environ.get('SUB', '')
d = sys.argv[1]
cols = ['scores', 'graph_bp', 'nodes', 'smoothing_s', 'graph_wall_s', 'threads', 'gap_pairs', 'strict_indels_impg',
        'ti_indel_precision', 'ti_indel_recall', 'ti_snv_precision', 'ti_snv_recall',
        'missing_CR85', 'missing_IFO1802', 'missing_ZP591', 'missing_frac_divergent', 'missing_other_mean', 'meets_rule']
rows = []
for s in sys.argv[2:]:
    p = os.path.join(d, s.replace(',', '_'))
    g = dict(zip(*[l.rstrip('\n').split('\t') for l in open(os.path.join(p, 'graph.tsv'))]))
    r = {'scores': s, 'graph_bp': g['bp'], 'nodes': g['nodes'], 'smoothing_s': g['smoothing_s'],
         'graph_wall_s': g['graph_wall_s'], 'threads': g['threads']}
    v = os.path.join(p, SUB)
    gp = [l.rstrip('\n').split('\t') for l in open(os.path.join(v, 'strict/cls/impg_only.counts.tsv'))
          if l.startswith('not in minimap2: gap pair')]
    assert len(gp) == 1, (p, gp)
    r['gap_pairs'] = gp[0][-1]
    for l in open(os.path.join(v, 'strict/strict.tsv')):
        f = l.rstrip('\n').split('\t')
        if f[0] == 'strict' and f[1] == 'indel': r['strict_indels_impg'] = f[2]
        if f[0] == 'ti' and f[1] in ('indel', 'snv'):
            r[f'ti_{f[1]}_precision'], r[f'ti_{f[1]}_recall'] = f[6], f[7]
    # hapvcf.py counts, per haplotype, VCF records whose allele is missing ('.'): the count grows with the number of
    # records, so missing_frac_divergent divides by all records of CR85, IFO1802 and ZP591 (alt + ref + missing + conflict)
    miss, tot = {}, {}
    for l in open(os.path.join(v, 'strict/hap/impg.hapcounts.tsv')):
        f = l.rstrip('\n').split('\t')
        if f[0] != 'haplotype':
            k = f[0].split('#')[0] + '#' + f[0].split('#')[1]
            miss[k], tot[k] = int(f[3]), sum(int(x) for x in f[1:5])
    div = ('CR85#0', 'IFO1802#0', 'ZP591#0')
    r['missing_frac_divergent'] = f'{sum(miss[h] for h in div) / sum(tot[h] for h in div):.4f}'
    for h in ('CR85', 'IFO1802', 'ZP591'): r[f'missing_{h}'] = str(miss[h + '#0'])
    other = [v for k, v in miss.items() if k.split('#')[0] not in ('CR85', 'IFO1802', 'ZP591', 'S288C')]
    r['missing_other_mean'] = f'{sum(other) / len(other):.0f}'
    rows.append(r)
today = [r for r in rows if r['scores'] == '5,4,6,2,24,1']
assert len(today) == 1, 'list 5,4,6,2,24,1 once: its numbers are the rule thresholds'
t = today[0]
print('\t'.join(cols))
for r in rows:
    ok = all(float(r[k]) >= float(t[k]) for k in ('ti_indel_recall', 'ti_snv_recall', 'ti_indel_precision'))
    r['meets_rule'] = 'reference' if r is t else ('yes' if ok else 'no')
    missing = [c for c in cols if c not in r]
    assert not missing, (r['scores'], missing)
    print('\t'.join(r[c] for c in cols))
