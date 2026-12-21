#!/usr/bin/env python3
"""One row per alternative (old, new, old11, A, B, C, and the yeast12 checks): sums over its pieces of wall, CPU (user +
sys) and written bytes, maxima of peak temp disk and peak process-tree RSS, sum of the per-piece temp peaks (the disk a
run needs if the pieces ran at the same time), PAF records, S. cerevisiae same-chromosome fraction and off-chromosome bp,
S288C#0 bp covered by each non-cerevisiae haplotype. Then the scaling to 176 haplotypes (scaling.tsv).
Usage: 17-summary.py W OUT_DIR   (W = the lambda01 work dir)"""
import collections, csv, os, sys, time
W, out = sys.argv[1:3]; os.makedirs(out, exist_ok=True)
log = lambda m: print(f"[{time.strftime('%F %T %Z')}] summary: {m}", file=sys.stderr, flush=True)
rd = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
def written(name):  # old and new: bytes written from /usr/bin/time
    for l in open(f'{W}/runs/{name}/time.txt'):
        if 'File system outputs' in l: return int(l.split(':')[1]) * 512
    sys.exit(f'no File system outputs in {W}/runs/{name}/time.txt')
P = {r['piece']: r for r in rd(f'{W}/pieces.tsv')}
for p, r in P.items():  # batch mode (piece A) logs each FastGA run as 'Aligning batch', not 'Calling FastGA'
    if r['fastga_calls'] == '0': r['fastga_calls'] = sum('Aligning batch' in l for l in open(f'{W}/pieces/{p}/align.log'))
for r in rd(f'{W}/runs.tsv'):  # the two runs of 01-run.sh as pieces
    P[r['name']] = dict(piece=r['name'], wall_s=r['wall_s'], user_s=r['user_s'], sys_s=r['sys_s'], peak_tree_rss_kib=r['peak_tree_rss_kib'],
                        peak_temp_alloc=r['peak_temp_alloc'], peak_temp_bytes=r['peak_temp_bytes'], fs_written_bytes=written(r['name']),
                        fastga_calls=1, paf_records=r['paf_lines'], cpus_busy_pct_before=r['cpus_busy_pct_before'])
alts = collections.OrderedDict([('old', ['old']), ('new', ['new'])])
for r in rd(f'{W}/alts.tsv'): alts.setdefault(r['alternative'], []).append(r['piece'])
alts.update([('v-new', ['v-new']), ('v-new-sweepga', ['v-new-sweepga']), ('v-old11', ['v-old11']), ('v-B', ['v-b1', 'v-b2', 'v-b3', 'v-b4'])])
G = 1e9
rows = []
for a, ps in alts.items():
    x = [P[p] for p in ps]; f = lambda k: [float(r[k]) for r in x]
    sp = {(r['species1'], r['species2']): r for r in rd(f'{W}/alts/{a}.species_pairs.tsv')}
    c = sp[('Saccharomyces cerevisiae',) * 2]
    row = dict(alternative=a, pieces=','.join(ps), fastga_calls=int(sum(f('fastga_calls'))), wall_s=round(sum(f('wall_s')), 1),
               cpu_s=round(sum(f('user_s')) + sum(f('sys_s')), 1), peak_tree_rss_gib=round(max(f('peak_tree_rss_kib')) / 2**20, 2),
               peak_temp_alloc_gb_max=round(max(f('peak_temp_alloc')) / G, 1), peak_temp_alloc_gb_sum=round(sum(f('peak_temp_alloc')) / G, 1),
               peak_temp_apparent_gb_max=round(max(f('peak_temp_bytes')) / G, 1), written_gb_sum=round(sum(f('fs_written_bytes')) / G, 1),
               paf_records=int(sum(f('paf_records'))), cer_aligned_bp=int(c['aligned_bp']), cer_same_chrom_frac=c['frac_same_chrom'],
               cer_offchrom_bp=int(c['aligned_bp']) - int(c['same_chrom_bp']),
               cpus_busy_pct_before='/'.join(r['cpus_busy_pct_before'] for r in x))
    for r in rd(f'{W}/alts/{a}.cover.tsv'): row[f"cover_{r['haplotype']}"] = int(r['s288c_nuclear_bp_covered'])
    rows.append(row)
def write(name, rs):
    keys = list(dict.fromkeys(k for r in rs for k in r))
    with open(f'{out}/{name}', 'w') as o:
        print('\t'.join(keys), file=o)
        for r in rs: print('\t'.join(str(r.get(k, 'NA')) for k in keys), file=o)
    log(f'wrote {out}/{name}: {len(rs)} rows')
write('alternatives.tsv', [r for r in rows if not r['alternative'].startswith('v-')])
write('validate.tsv', [r for r in rows if r['alternative'].startswith('v-')])
# Scaling to 176 haplotypes (156 S. cerevisiae, 20 others): a piece costs (temp peak, CPU, wall, written) in proportion to its
# query x target haplotype pairs. All-pairs runs: (176/48)^2. A: x (176/48)^2, except the part of its temp peak present at
# the first pair (one FASTA and one GDB per haplotype), scaled by the bp, 2,091,237,845 / 572,101,780; the rest of A's peak is
# the joined unfiltered PAF of all pairs, which grows with the pairs.
# B: b1 x (156/43)^2, b2 and b3 x (20 x 156)/(5 x 43), b4 x (20/5)^2. C: groups of all176 (13-groups.py), with per-pair rates
# from the measured C pieces: within groups (old seeds) and from a group to the rest (-H).
hs = lambda p: [l.strip() for l in open(p) if l.strip()]
n48 = {p: len(hs(f'{W}/input/{p}.haplotypes.txt')) for p in ['cer43', 'non5']}
nc, nn = 156, 20; N = 176
assert n48 == {'cer43': 43, 'non5': 5}, n48
K = ['peak_temp_alloc', 'cpu', 'wall_s', 'fs_written_bytes']
val = lambda p, k: float(P[p]['user_s']) + float(P[p]['sys_s']) if k == 'cpu' else float(P[p][k])
def pairs48(p):
    if p in ('old', 'new', 'old11', 'A'): return 48 * 48
    if p == 'b1': return 43 * 43
    if p in ('b2', 'b3'): return 43 * 5
    if p == 'b4': return 5 * 5
    g = p.split('-')[1]; m = len(hs(f'{W}/input/c-{g}.list'))
    return m * m if p.endswith('-within') else m * (48 - m)
import datetime
t1 = next(l for l in open(f'{W}/pieces/A/align.log') if 'Aligning batch' in l)  # first pair: '[2026-12-21T15:38:03Z INFO ...'
t1 = datetime.datetime.strptime(t1[1:21], '%Y-%m-%dT%H:%M:%SZ').replace(tzinfo=datetime.timezone.utc).timestamp()
a_fixed = float([r for r in rd(f'{W}/pieces/A/disk.tsv') if float(r['epoch']) <= t1][-1]['total_alloc'])
log(f'A: temp disk at the first pair {a_fixed / G:.2f} GB, peak {val("A", "peak_temp_alloc") / G:.2f} GB')
groups176 = [int(r['size']) for r in rd(f'{W}/mash/all176.groups.tsv')]
sc = []
for a in ['old', 'new', 'old11', 'A', 'B', 'C']:
    ps = alts[a]
    if a in ('old', 'new', 'old11', 'A'):
        f = (N / 48) ** 2; s = {k: val(ps[0], k) * f for k in K}; peak = [s['peak_temp_alloc'] if a != 'A' else a_fixed * 2091237845 / 572101780 + (val('A', 'peak_temp_alloc') - a_fixed) * f]
    elif a == 'B':
        fac = {'b1': (nc / 43) ** 2, 'b2': nc * nn / (43 * 5), 'b3': nc * nn / (43 * 5), 'b4': (nn / 5) ** 2}
        s = {k: sum(val(p, k) * fac[p] for p in ps) for k in K}; peak = [val(p, 'peak_temp_alloc') * fac[p] for p in ps]
    else:
        within = [p for p in ps if p == 'b1' or p.endswith('-within')]; cross = [p for p in ps if p not in within]
        rate = lambda grp, k: sum(val(p, k) for p in grp) / sum(pairs48(p) for p in grp)
        jobs = [('within', m * m) for m in groups176 if m > 1] + [('cross', m * (N - m)) for m in groups176]
        s = {k: sum(rate(within if t == 'within' else cross, k) * n for t, n in jobs) for k in K}
        peak = [rate(within if t == 'within' else cross, 'peak_temp_alloc') * n for t, n in jobs]
    sc.append(dict(alternative=a, peak_temp_alloc_gb_max_176=round(max(peak) / G), peak_temp_alloc_gb_sum_176=round(sum(peak) / G),
                   cpu_h_176=round(s['cpu'] / 3600, 1), wall_h_176_sequential=round(s['wall_s'] / 3600, 1), written_gb_176=round(s['fs_written_bytes'] / G)))
write('scaling.tsv', sc)
