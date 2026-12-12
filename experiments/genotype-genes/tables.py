#!/usr/bin/env python3
"""Report tables of one region set (after 06-score.sh).

Usage: tables.py W SET OUT_PREFIX [NAME=SUBSET.bed ...]
Each NAME=SUBSET.bed (regions of the set, e.g. a published gene set, lists.py) adds rows for that subset and for its
intersection with the regions COSIGT could build (NAME&cosigt_built) to scoreA, agreement and scoreB.

Writes OUT_PREFIX.scoreA.tsv: per sample and tool, regions in the set, regions called, regions scored (both true
haplotypes have a homologous interval, genotype_score.py), both_correct count and bp fraction over the scored regions.
OUT_PREFIX.agreement.tsv: per sample and impg setting, regions scored for both tools (a region without a call counts as
not right; regions that genotype_score.py cannot score for one tool are left out), classes both / only_impg / only_cosigt
/ neither, on all such regions and on the regions COSIGT could build.
OUT_PREFIX.scoreB.tsv: per sample and tool, median QV over called haplotypes and the bp fraction with QVfrac >= 0.8, on
the regions all three tools called and both truth haplotypes exist (cosigt_qv.py 'common').
OUT_PREFIX.genes.tsv (complex set only): per gene, its region, the region length, and for sim.30 (BBF 30X) and
pos.AIS.30 (AIS 30X) each tool's call, score A status and QV1/QV2/QVfrac.
"""
import collections, csv, os, statistics, sys

W, SET, out = sys.argv[1:4]
O = f'{W}/score/{SET}'
# impg_new and impg_old: genotype-infer with impg main 51866e0, its defaults (#426 rule) and span 0.8, ratio 0; impg_new_0e25462: 0e25462;
# impg_graph, impg_graph_ln: graph path with d98a430; impg_graph_wq: same graphs and GAFs, genotype steps with 51866e0
TOOLS = ['impg_new', 'impg_new_0e25462', 'impg_old', 'impg_graph', 'impg_graph_ln', 'impg_graph_wq', 'cosigt']
bed = [l.rstrip('\n').split('\t') for l in open(f'{W}/regions/{SET}.refined.bed')]
key = lambda c, s, e: f'S288C#0#{c}:{s}-{e}'
regions = {key(*r[:3]): r for r in bed}
built = {key(*r[0].rsplit('_', 2)) for r in csv.reader(open(f'{W}/regions/{SET}.refined.flanks.tsv'), delimiter='\t') if r[0] != 'region' and int(r[1]) > 0}
SUBS = {}
for a in sys.argv[4:]:
    n, p = a.split('=', 1); SUBS[n] = {key(*l.split('\t')[:3]) for l in open(p)}
    assert SUBS[n] <= set(regions), f'{p}: regions outside {SET}.refined.bed'
EXTRA = [x for n, k in SUBS.items() for x in ((n, k), (f'{n}&cosigt_built', k & built))]
def rd(p): return list(csv.DictReader(open(p), delimiter='\t'))
win = {t: {(r['sample'], r['window']): r for r in rd(f'{O}/A.{t}/windows.tsv')} for t in TOOLS}
summ = {t: {r['sample']: r for r in rd(f'{O}/A.{t}/summary.tsv')} for t in TOOLS}
samples = list(summ['cosigt'])
# scorable regions: both true haplotypes have a homologous interval (genotype_score.py status other than
# true_haplotype_absent on the placeholder mosaic, every region called S288C#0/S288C#0); this does not depend on any call
scorable = collections.defaultdict(set)
for r in rd(f'{O}/A.placeholder/windows.tsv'):
    if r['status'] != 'true_haplotype_absent': scorable[r['sample']].add(r['window'])
bp = lambda w: int(w.rsplit(':', 1)[1].split('-')[1]) - int(w.rsplit(':', 1)[1].split('-')[0])
with open(f'{out}.scoreA.tsv', 'w') as o:
    o.write('sample\ttool\tsubset\tregions\tscorable\tcalled_scored\tboth_correct\tone_correct\tnone_correct\tno_call\t'
            'v1_both_correct_bp_frac_of_called\tv2_both_correct_bp_frac_of_scorable\n')
    for s in samples:
        for t in TOOLS:
            for sub, keep in [('all', set(regions)), ('cosigt_built', set(regions) & built), ('cosigt_not_built', set(regions) - built)] + EXTRA:
                sc = scorable[s] & keep
                st = collections.Counter(win[t][(s, w)]['status'] if (s, w) in win[t] else 'no_call' for w in sc)
                called = [w for w in sc if (s, w) in win[t]]
                good = sum(bp(w) for w in sc if (s, w) in win[t] and win[t][(s, w)]['status'] == 'both_correct')
                cb = sum(bp(w) for w in called)
                o.write(f"{s}\t{t}\t{sub}\t{len(keep)}\t{len(sc)}\t{len(called)}\t{st['both_correct']}\t{st['one_correct']}\t{st['none_correct']}\t{st['no_call']}\t"
                        f"{good / cb if cb else float('nan'):.4f}\t{good / sum(bp(w) for w in sc) if sc else float('nan'):.4f}\n")
npass_all = {key(*r[0].rsplit('_', 2)): r[1] for r in csv.reader(open(f'{W}/regions/{SET}.refined.flanks.tsv'), delimiter='\t') if r[0] != 'region'}
with open(f'{out}.regions.tsv', 'w') as o:
    o.write('region\tlabel\tbp\tcosigt_contigs_passing_flanks\tsample\tscorable\t' + '\t'.join(f'{t}_call\t{t}_status' for t in TOOLS) + '\n')
    for w, r in regions.items():
        for s in samples:
            v = []
            for t in TOOLS:
                x = win[t].get((s, w)); v += [f"{x['phase0']}/{x['phase1']}", x['status']] if x else ['-', 'no_call' if w in scorable[s] else 'not_scorable']
            o.write(f"{w}\t{r[3]}\t{bp(w)}\t{npass_all[w]}\t{s}\t{int(w in scorable[s])}\t" + '\t'.join(v) + '\n')
with open(f'{out}.agreement.tsv', 'w') as o:
    o.write('sample\timpg\tsubset\tregions\tboth\tonly_impg\tonly_cosigt\tneither\n')
    for s in samples:
        for t in TOOLS[:-1]:
            for sub, keep in [('all_scorable', scorable[s] & set(regions)), ('cosigt_built', scorable[s] & built)] + [(n, scorable[s] & k) for n, k in EXTRA]:
                c = collections.Counter()
                for w in keep:
                    a = win[t].get((s, w), {}).get('status') == 'both_correct'; b = win['cosigt'].get((s, w), {}).get('status') == 'both_correct'
                    c[{(1, 1): 'both', (1, 0): 'only_impg', (0, 1): 'only_cosigt', (0, 0): 'neither'}[(a, b)]] += 1
                o.write(f"{s}\t{t}\t{sub}\t{len(keep)}\t{c['both']}\t{c['only_impg']}\t{c['only_cosigt']}\t{c['neither']}\n")
qv = collections.defaultdict(dict)
for r in rd(f'{O}/B/qv_regions.tsv'): qv[(r['tool'], r['sample'])][r['region']] = r
with open(f'{out}.scoreB.tsv', 'w') as o:
    o.write('sample\tsubset\ttool\tregions_common\tmedian_QV_pred\tmedian_QV_max\tbp_frac_QVfrac_ge_0.8\tmedian_QVfrac\n')
    lab = lambda w: w.split('#')[2].replace(':', '_').replace('-', '_')   # S288C#0#chrI:0-10000 -> chrI_0_10000
    for s, (sub, keep) in ((s, x) for s in samples for x in [('all', set(regions))] + [(n, k) for n, k in SUBS.items()]):
        common = set.intersection(*(set(qv[(t, s)]) for t in TOOLS)) & {lab(w) for w in keep}
        for t in TOOLS:
            v = [qv[(t, s)][k] for k in common]
            if not v: o.write(f'{s}\t{sub}\t{t}\t0\tNA\tNA\tNA\tNA\n'); continue
            bp = sum(int(x['region_bp']) for x in v)
            o.write(f"{s}\t{sub}\t{t}\t{len(v)}\t{statistics.median([float(x['QV_1_pred']) for x in v] + [float(x['QV_2_pred']) for x in v]):.2f}\t"
                    f"{statistics.median([float(x['QV_1_max']) for x in v] + [float(x['QV_2_max']) for x in v]):.2f}\t"
                    f"{sum(int(x['region_bp']) for x in v if float(x['QVfrac']) >= 0.8) / bp:.4f}\t{statistics.median(float(x['QVfrac']) for x in v):.4f}\n")
if SET == 'complex':
    genes = {g['gene']: g for g in rd(f'{W}/regions/complex.genes.tsv')}
    with open(f'{out}.genes.tsv', 'w') as o:
        cols = [f'{s}.{t}.{f}' for s in ('sim.30', 'pos.AIS.30') for t in TOOLS for f in ('call', 'A', 'QV1', 'QV2', 'QVfrac')]
        o.write('gene\tsystematic\tcategory\tregion\tregion_bp\tcosigt_contigs_passing\t' + '\t'.join(cols) + '\n')
        npass = {key(*r[0].rsplit('_', 2)): r[1] for r in csv.reader(open(f'{W}/regions/complex.refined.flanks.tsv'), delimiter='\t') if r[0] != 'region'}
        for c, s, e, lab in bed:
            w = key(c, s, e); rk = f'{c}_{s}_{e}'
            for g in lab.split('+'):
                vals = []
                for smp in ('sim.30', 'pos.AIS.30'):
                    for t in TOOLS:
                        x = win[t].get((smp, w)); q = qv[(t, smp)].get(rk)
                        vals += [f"{x['phase0']}/{x['phase1']}" if x else 'no_call_or_unscored', x['status'] if x else 'NA'] + ([q['QV_1_pred'], q['QV_2_pred'], q['QVfrac']] if q else ['NA'] * 3)
                o.write(f"{g}\t{genes[g]['systematic']}\t{genes[g]['category']}\t{c}:{s}-{e}\t{int(e) - int(s)}\t{npass[w]}\t" + '\t'.join(vals) + '\n')
print(f'{SET}: tables written to {out}.*', file=sys.stderr)
