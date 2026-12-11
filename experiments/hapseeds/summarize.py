#!/usr/bin/env python3
"""Markdown tables of the 4 configurations from the outputs of 01-run.sh. Usage: summarize.py W CONFIG... > tables.md"""
import csv, os, statistics, sys
W, cfgs = sys.argv[1], sys.argv[2:]
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
steps = {r[0]: r for r in csv.reader(open(f'{W}/steps.tsv'), delimiter='\t')}  # last run of each step
st = lambda c, s: steps[f'{c}.{s}']
cpu = lambda r: float(r[3]) + float(r[4])
gb = lambda r: int(r[5]) / 1048576
SP = {'Saccharomyces cerevisiae': 'cer', 'Saccharomyces paradoxus': 'par', 'Saccharomyces kudriavzevii': 'kud'}
def md(head, rows): return '| ' + ' | '.join(head) + ' |\n|' + '---|' * len(head) + '\n' + ''.join('| ' + ' | '.join(map(str, r)) + ' |\n' for r in rows)
out = []
# 1) cost of every step
rows = []
for c in cfgs:
    for s in ['align', 'index', 'depth', 'partition.gfa', 'lace', 'check', 'chrV.graph', 'chrV.paf']:
        if f'{c}.{s}' not in steps: rows.append([c, s, 'not run'] + [''] * 5); continue
        r = st(c, s); rows.append([c, s, r[1], f'{float(r[2]):.1f}', f'{cpu(r):.1f}', f'{gb(r):.2f}', r[6], r[7]])
out.append('### Cost of every step (pinned CPUs 96-127)\n\n' + md(['config', 'step', 'exit', 'wall s', 'CPU s (user+sys)', 'peak RSS GB', 'load avg 1 min', 'pinned CPUs busy % before'], rows))
# 2) main table
rows = []
for c in cfgs:
    sp = {(SP[r['species1']], SP[r['species2']]): r for r in tsv(f'{W}/{c}/paf.species_pairs.tsv')}
    hp = tsv(f'{W}/{c}/paf.hap_pairs.tsv')
    ref_kud = [int(r['covered_bp_hap1']) for r in hp if r['hap1'] == 'S288C#0' and SP[r['species2']] == 'kud']
    off = len(tsv(f'{W}/{c}/paf.offchrom.tsv'))
    dep = tsv(f'{W}/{c}/species_depth.chrom.tsv'); L = sum(int(r['end']) - int(r['start']) for r in dep)
    d = [sum(float(r[k]) * (int(r['end']) - int(r['start'])) for r in dep) / L for k in list(dep[0])[3:]]
    ok = os.path.exists(f'{W}/{c}/laced.check.tsv')
    chk = tsv(f'{W}/{c}/laced.check.tsv')[0] if ok else None
    sh = {r['graph'].split('.')[-1]: r for r in tsv(f'{W}/{c}/sharing.tsv')}
    a, p = st(c, 'align'), st(c, 'partition.gfa')
    rows.append([c, f'{float(a[2]):.0f} / {cpu(a):.0f} / {gb(a):.2f}', sum(1 for _ in open(f'{W}/{c}/aln/alignments.paf')),
                 f'{min(ref_kud):,}-{max(ref_kud):,}',
                 ' / '.join(sp[k]['frac_same_chrom'] for k in [('cer', 'cer'), ('cer', 'par'), ('cer', 'kud')]), off,
                 ' / '.join(f'{x:.2f}' for x in d),
                 f"{sum(1 for _ in open(f'{W}/{c}/gfa.list'))}, {float(p[2]):.0f} s, {gb(p):.1f} GB" if ok else f"failed (exit {p[1]}) after {float(p[2]):.0f} s",
                 f"{float(st(c, 'lace')[2]):.0f} s, {gb(st(c, 'lace')):.1f} GB" if ok else 'not run',
                 f"{chk['paths_equal']} of {chk['fasta_sequences']} sequences ({chk['paths_differ']} differ, {int(chk['fasta_bp_without_path']):,} bp without path)" if ok else 'not run',
                 f"{sh['graph']['pct_all_12']} / {sh['paf']['pct_all_12']}"])
out.append('### The 4 configurations\n\n' + md(['config', 'align wall s / CPU s / peak RSS GB', 'PAF records', 'S288C bp covered by each S. kudriavzevii haplotype (min-max of 3)',
    'fraction of aligned bp on the same chromosome cer-cer / cer-par / cer-kud', 'off-chromosome records >= 10 kb', 'depth on S288C: mean haplotypes per base cer / par / kud',
    'partition: graphs, wall, peak RSS', 'lace: wall, peak RSS', 'laced paths equal to input', 'chrV % S288C bp shared by all 12: impg graph / graph from cut PAF'], rows))
# 3) species pairs
rows = []
for c in cfgs:
    for r in tsv(f'{W}/{c}/paf.species_pairs.tsv'):
        rows.append([c, SP[r['species1']] + '-' + SP[r['species2']], r['hap_pairs'], r['records'], f"{int(r['aligned_bp']):,}", f"{int(r['same_chrom_bp']):,}", r['frac_same_chrom']])
out.append('### Aligned bp per species pair (both directions of each alignment counted)\n\n' + md(['config', 'species pair', 'haplotype pairs', 'records', 'aligned bp', 'aligned bp on the same chromosome', 'fraction'], rows))
# 3b) off-chromosome records by length
ob = {c: tsv(f'{W}/{c}/paf.offchrom_bins.tsv') for c in cfgs}
rows = [[r['aligned_bp_bin']] + [f"{int(ob[c][i]['records']):,} / {int(ob[c][i]['aligned_bp']):,}" for c in cfgs] for i, r in enumerate(ob[cfgs[0]])]
rows.append(['total'] + [f"{sum(int(r['records']) for r in ob[c]):,} / {sum(int(r['aligned_bp']) for r in ob[c]):,}" for c in cfgs])
out.append('### Off-chromosome records between haplotypes, by aligned bp of the record (records / aligned bp)\n\n' + md(['record length'] + cfgs, rows))
# 4) S. cerevisiae haplotype x other-species haplotype: bp of the S. cerevisiae haplotype covered
hp = {c: {(r['hap1'], r['hap2']): r for r in tsv(f'{W}/{c}/paf.hap_pairs.tsv')} for c in cfgs}
pairs = [k for k in hp[cfgs[0]] if SP[hp[cfgs[0]][k]['species1']] == 'cer' and SP[hp[cfgs[0]][k]['species2']] != 'cer']
rows = [[a, b] + [f"{int(hp[c][(a, b)]['covered_bp_hap1']):,} ({hp[c][(a, b)]['frac_same_chrom']})" if (a, b) in hp[c] else '0' for c in cfgs] for a, b in pairs]
out.append('### bp of each S. cerevisiae haplotype covered by alignments with each S. paradoxus and S. kudriavzevii haplotype (fraction of aligned bp on the same chromosome)\n\n' + md(['S. cerevisiae', 'partner'] + cfgs, rows))
# 5) S. kudriavzevii coverage of the S288C chromosomes
kc = {c: tsv(f'{W}/{c}/paf.kud_cover.tsv') for c in cfgs}
kud = list(kc[cfgs[0]][0])[2:-1]
rows = [[r['chrom'].split('#')[2], f"{int(r['length']):,}"] + [' / '.join(f"{100 * int(kc[c][i][h]) / int(r['length']):.1f}" for h in kud) for c in cfgs]
        for i, r in enumerate(kc[cfgs[0]])]
out.append(f"### % of each S288C chromosome covered by alignments with {' / '.join(kud)}\n\n" + md(['chrom', 'bp'] + cfgs, rows))
# 6) replicate alignment timing
if os.path.exists(f'{W}/timing.tsv'):
    tm = list(csv.reader(open(f'{W}/timing.tsv'), delimiter='\t')); rows = []
    for c in cfgs:
        r = [x for x in tm if x[0].rsplit('.', 2)[0] == c]
        f = lambda v: f'{statistics.median(v):.1f} ({min(v):.1f}-{max(v):.1f})'
        rows.append([c, len(r), ','.join(x[1] for x in r), f([float(x[2]) for x in r]), f([cpu(x) for x in r]), f([gb(x) for x in r]),
                     f([float(x[6]) for x in r]), f([float(x[7]) for x in r])])
    out.insert(1, '### impg align, 3 replicates per configuration (median, min-max)\n\n' + md(['config', 'runs', 'exit', 'wall s', 'CPU s', 'peak RSS GB', 'load avg 1 min', 'pinned CPUs busy % before'], rows))
print('\n'.join(out))
