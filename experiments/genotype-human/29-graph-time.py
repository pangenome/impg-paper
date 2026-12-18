#!/usr/bin/env python3
"""Graph-building time and memory per region: impg 4c9ab4f1 (05-graph-region.sh steps.tsv, query step), impg with unchop
(27-impg-graph-rebuild.sh time.tsv), both -t 1, and COSIGT's PGGB (pggb_construct snakemake benchmark, 24 threads; the
last benchmark run directory when a region ran more than once). Prints sums (wall s, CPU s) and max peak RSS (MB), and
writes the per-region table to OUT.tsv.
Usage: 29-graph-time.py TAG OUT.tsv (lambda01)"""
import glob, re, sys
W = '/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-human'; F = '/moosefs/guarracino/impg-paper/genotype-human-full'
tag, out = sys.argv[1:]
regions = [l.strip() for l in open(f'{W}/cosigt-mode/regions.txt')]
pggb = {}
for p in sorted(glob.glob(f'{W}/cosigt-run/benchmarks.*/*.pggb_construct.benchmark.txt'), key=lambda p: int(re.search(r'\.(\d+)/', p).group(1))):
    v = open(p).read().splitlines()[1].split('\t'); pggb[p.split('/')[-1].split('.')[1]] = tuple(float('nan') if v[i] == 'NA' else float(v[i]) for i in (0, 9, 2))
rows = []
for r in regions:
    q = [l.split('\t') for l in open(f'{F}/graph/{r}/steps.tsv') if l.split('\t')[1] == 'query'][-1]
    old = (float(q[3]), float(q[4]) + float(q[5]), int(q[6]) / 1024)
    t = open(f'{W}/cosigt-mode/graph-{tag}/{r}/time.tsv').read().strip().split('\n')[-1].split('\t')
    new = (float(t[1]), float(t[2]) + float(t[3]), int(t[4]) / 1024)
    rows.append((r, old, new, pggb[r]))
with open(out, 'w') as o:
    o.write('region\told_wall\told_cpu\told_rss_mb\tnew_wall\tnew_cpu\tnew_rss_mb\tpggb_wall\tpggb_cpu\tpggb_rss_mb\n')
    for r, *v in rows: o.write('\t'.join([r] + [f'{x:.2f}' for t in v for x in t]) + '\n')
for i, n in enumerate(('impg 4c9ab4f1', f'impg {tag}', 'PGGB (COSIGT)')):
    print(f'{n}\twall-sum {sum(x[i+1][0] for x in rows):.0f} s\tCPU-sum {sum(x[i+1][1] for x in rows if x[i+1][1] == x[i+1][1]):.0f} s ({sum(x[i+1][1] != x[i+1][1] for x in rows)} NA)\tmax wall {max(x[i+1][0] for x in rows):.0f} s\tmax RSS {max(x[i+1][2] for x in rows if x[i+1][2] == x[i+1][2]):.0f} MB ({sum(x[i+1][2] != x[i+1][2] for x in rows)} NA)')
