#!/usr/bin/env python3
"""Summary of 41-det-cost-all.sh (impg query plain against --deterministic, -t 8, 326 regions, 2 runs per mode, interleaved).
Per mode: runs, wall-sum h, CPU-sum h (user + sys), max peak RSS MB. Per region: ratio det / plain of wall and of CPU (mean of the
2 runs each), distribution (min, 10th, 25th, median, 75th, 90th percentile, max). Run-to-run: plain.2 / plain.1 and det.2 / det.1
wall ratios (the noise floor). Fingerprints (det-gfa_fp.py): regions whose 2 graphs are identical, per mode.
Usage: 44-det-cost-summary.py time.tsv fp.tsv OUT_PREFIX   (writes OUT_PREFIX.modes.tsv, OUT_PREFIX.ratios.tsv)"""
import collections, statistics, sys
t, fp, out = sys.argv[1:4]
rows = [l.rstrip('\n').split('\t') for l in open(t)]
bad = [r for r in rows if r[2] != '0']
if bad: raise SystemExit(f'{len(bad)} failed runs, first {bad[0]}')
d = {(r[0], r[1]): (float(r[3]), float(r[4]) + float(r[5]), int(r[6]) / 1024) for r in rows}
regs = sorted({r[0] for r in rows})
miss = [(g, n) for g in regs for n in ('plain.1', 'det.1', 'plain.2', 'det.2') if (g, n) not in d]
if miss: raise SystemExit(f'missing runs: {miss[:5]} ({len(miss)})')
print(f'{len(rows)} runs, {len(regs)} regions', file=sys.stderr)
def q(v):
    v = sorted(v); qs = statistics.quantiles(v, n=20)
    return [v[0], qs[1], qs[4], statistics.median(v), qs[14], qs[17], v[-1]]
with open(f'{out}.modes.tsv', 'w') as o:
    o.write('mode\truns\twall_sum_h\tcpu_sum_h\tmax_peak_rss_mb\n')
    for m in ('plain', 'det'):
        k = [(g, f'{m}.{i}') for g in regs for i in (1, 2)]
        o.write(f'{m}\t{len(k)}\t{sum(d[x][0] for x in k) / 3600:.3f}\t{sum(d[x][1] for x in k) / 3600:.3f}\t{max(d[x][2] for x in k):.1f}\n')
        for i in (1, 2):
            k = [(g, f'{m}.{i}') for g in regs]
            o.write(f'{m}.{i}\t{len(k)}\t{sum(d[x][0] for x in k) / 3600:.3f}\t{sum(d[x][1] for x in k) / 3600:.3f}\t{max(d[x][2] for x in k):.1f}\n')
mean = lambda g, m, j: (d[g, f'{m}.1'][j] + d[g, f'{m}.2'][j]) / 2
ratios = {'det/plain wall': [mean(g, 'det', 0) / mean(g, 'plain', 0) for g in regs],
          'det/plain cpu': [mean(g, 'det', 1) / mean(g, 'plain', 1) for g in regs],
          'det/plain peak rss': [mean(g, 'det', 2) / mean(g, 'plain', 2) for g in regs],
          'plain.2/plain.1 wall': [d[g, 'plain.2'][0] / d[g, 'plain.1'][0] for g in regs],
          'det.2/det.1 wall': [d[g, 'det.2'][0] / d[g, 'det.1'][0] for g in regs]}
with open(f'{out}.ratios.tsv', 'w') as o:
    o.write('ratio\tregions\tmin\tp10\tp25\tmedian\tp75\tp90\tmax\tregions_above_1.10\n')
    for k, v in ratios.items(): o.write(f'{k}\t{len(v)}\t' + '\t'.join(f'{x:.3f}' for x in q(v)) + f'\t{sum(x > 1.1 for x in v)}\n')
f = collections.defaultdict(dict)
for l in open(fp):
    g, n, s = l.rstrip('\n').split('\t'); f[g][n] = s
for m in ('plain', 'det'):
    same = sum(f[g].get(f'{m}.1') == f[g].get(f'{m}.2') is not None for g in regs)
    print(f'{m}: identical graphs in {same} of {len(regs)} regions', file=sys.stderr)
print(f'det.1 and plain.1 identical graphs: {sum(f[g].get("det.1") == f[g].get("plain.1") for g in regs)} of {len(regs)}', file=sys.stderr)
