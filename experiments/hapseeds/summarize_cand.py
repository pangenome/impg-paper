#!/usr/bin/env python3
"""Table of the middle-way candidates next to the 4 first configurations, and the Pareto front of S. kudriavzevii coverage
against alignment CPU time. Usage: summarize_cand.py W > cand_tables.md
Coverage = mean over the 3 S. kudriavzevii haplotypes of the S288C#0 bp covered by alignments with that haplotype.
Cost = CPU s (user + sys) of the single impg align run of each configuration (01-run.sh or 05-candidates.sh)."""
import csv, os, re, sys
W = sys.argv[1]
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
SP = {'Saccharomyces cerevisiae': 'cer', 'Saccharomyces paradoxus': 'par', 'Saccharomyces kudriavzevii': 'kud'}
def lists(var):
    s = open(f'{W}/scripts/config.sh').read().split(f'{var}="', 1)[1].split('"', 1)[0]
    return [l.split('|', 1) for l in s.splitlines()]
steps = {r[0]: r for f in ['steps.tsv', 'cand_steps.tsv'] for r in csv.reader(open(f'{W}/{f}'), delimiter='\t')}
rows, pts = [], []
for (name, flags), d in [(c, f'{W}/{c[0]}') for c in lists('CONFIGS')] + [(c, f'{W}/cand/{c[0]}') for c in lists('CANDS')]:
    a = steps.get(f'{name}.align')
    if a is None or a[1] != '0' or not os.path.exists(f'{d}/paf.species_pairs.tsv'):
        rows.append([name, flags or 'none', 'failed or not run'] + [''] * 9); continue
    f = re.search(r'k-mer frequency (\d+)', open(f'{d}/align.log').read()).group(1)
    if os.path.getsize(f'{d}/aln/alignments.paf') == 0:
        rows.append([name, flags, f"{'-H ' if 'haplotype-seeds' in flags else ''}-f{f}", f'{float(a[2]):.0f} / {float(a[3]) + float(a[4]):.0f} / {int(a[5]) / 1048576:.2f}',
                     '0 (empty PAF, impg align exit 0)'] + [''] * 5); continue
    sp = {(SP[r['species1']], SP[r['species2']]): r for r in tsv(f'{d}/paf.species_pairs.tsv')}
    kud = [int(r['covered_bp_hap1']) for r in tsv(f'{d}/paf.hap_pairs.tsv') if r['hap1'] == 'S288C#0' and SP[r['species2']] == 'kud']
    ob = tsv(f'{d}/paf.offchrom_bins.tsv')
    dep = tsv(f'{d}/species_depth.chrom.tsv'); L = sum(int(r['end']) - int(r['start']) for r in dep)
    dp = [sum(float(r[k]) * (int(r['end']) - int(r['start'])) for r in dep) / L for k in list(dep[0])[3:]]
    sh = tsv(f'{d}/sharing.tsv'); sh = [r for r in sh if r['graph'].endswith('chrV.paf')][0]
    cpu, rss = float(a[3]) + float(a[4]), int(a[5]) / 1048576
    nrec = sum(1 for _ in open(f'{d}/aln/alignments.paf'))
    pts.append((name, sum(kud) / 3, cpu, rss))
    rows.append([name, flags or 'none', f"{'-H ' if 'haplotype-seeds' in flags else ''}-f{f}", f'{float(a[2]):.0f} / {cpu:.0f} / {rss:.2f}', f'{nrec:,}',
                 f'{min(kud):,}-{max(kud):,}', ' / '.join(sp[k]['frac_same_chrom'] for k in [('cer', 'cer'), ('cer', 'par'), ('cer', 'kud')]),
                 f"{sum(int(r['records']) for r in ob):,} / {sum(int(r['aligned_bp']) for r in ob):,}", ' / '.join(f'{x:.2f}' for x in dp), sh['pct_all_12']])
md = lambda h, rs: '| ' + ' | '.join(h) + ' |\n|' + '---|' * len(h) + '\n' + ''.join('| ' + ' | '.join(map(str, r)) + ' |\n' for r in rs)
print('### Middle-way candidates (one impg align run each, shared host)\n')
print(md(['config', 'flags', 'FastGA seeds', 'align wall s / CPU s / peak RSS GB', 'PAF records', 'S288C bp covered by each kud haplotype (min-max)',
          'same-chromosome fraction cer-cer / cer-par / cer-kud', 'off-chromosome records / aligned bp', 'depth on S288C cer / par / kud',
          'chrV % S288C bp shared by all 12 (graph from cut PAF)'], rows))
front = [p for p in pts if not any(q[1] >= p[1] and q[2] <= p[2] and (q[1] > p[1] or q[2] < p[2]) for q in pts)]
print('### Pareto front: S. kudriavzevii coverage (mean of 3 haplotypes) against align CPU s\n')
print(md(['config', 'mean S288C bp covered per kud haplotype', 'align CPU s', 'peak RSS GB'],
         [[n, f'{c:,.0f}', f'{u:.0f}', f'{r:.2f}'] for n, c, u, r in sorted(front, key=lambda p: p[2])]))
if os.path.exists(f'{W}/cand_timing.tsv'):
    import statistics
    tm = list(csv.reader(open(f'{W}/cand_timing.tsv'), delimiter='\t')); names = list(dict.fromkeys(r[0].rsplit('.', 2)[0] for r in tm)); out = []
    g = lambda v: f'{statistics.median(v):.1f} ({min(v):.1f}-{max(v):.1f})'
    for n in names:
        r = [x for x in tm if x[0].rsplit('.', 2)[0] == n]
        out.append([n, len(r), ','.join(x[1] for x in r), g([float(x[2]) for x in r]), g([float(x[3]) + float(x[4]) for x in r]),
                    g([int(x[5]) / 1048576 for x in r]), g([float(x[6]) for x in r]), g([float(x[7]) for x in r])])
    print('### impg align of the closest candidates, 3 replicates in rotated order (median, min-max)\n')
    print(md(['config', 'runs', 'exit', 'wall s', 'CPU s', 'peak RSS GB', 'load avg 1 min', 'pinned CPUs busy % before'], out))
print('All points (config, coverage, CPU s, RSS GB): ' + '; '.join(f'{n} {c:,.0f} {u:.0f} {r:.2f}' for n, c, u, r in sorted(pts, key=lambda p: p[2])))
