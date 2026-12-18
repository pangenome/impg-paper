#!/usr/bin/env python3
"""Node mean path coverage (steps on the node / paths, as COSIGT's coverage_outliers.r) of COSIGT's PGGB graph and of the
impg 4c9ab4f1 graph of each region: nodes, paths, Q1, Q3, coverage-outlier nodes, nodes with mean exactly 1, and the bp
of nodes visited by every path exactly once.
Usage: 25-graph-coverage.py OUT.tsv (lambda01)"""
import gzip, sys, time
from concurrent.futures import ProcessPoolExecutor
W = '/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-human'; F = '/moosefs/guarracino/impg-paper/genotype-human-full'
def log(m): print(f'[{time.strftime("%FT%T")}] 25-graph-coverage: {m}', file=sys.stderr, flush=True)
def q7(x, p):
    i = 1 + (len(x) - 1) * p; lo = int(i); hi = -(-i // 1)
    return x[lo - 1] if i == lo or x[int(hi) - 1] == x[lo - 1] else (1 - (i - lo)) * x[lo - 1] + (i - lo) * x[int(hi) - 1]
def stats(path):
    op = gzip.open if path.endswith('.gz') else open
    seglen, visits, npath = {}, {}, 0
    with op(path, 'rt') as f:
        for l in f:
            if l[0] == 'S':
                t = l.split('\t', 3); seglen[t[1]] = len(t[2].rstrip('\n'))
            elif l[0] == 'P':
                npath += 1
                for s in l.split('\t')[2].split(','):
                    n = s[:-1]; visits[n] = visits.get(n, 0) + 1
    mean = sorted(visits.get(n, 0) / npath for n in seglen)
    a, b = q7(mean, .25), q7(mean, .75); lo, hi = a - 1.5 * (b - a), b + 1.5 * (b - a)
    out = sum(not (lo <= m <= hi) for m in mean)
    one = [n for n in seglen if visits.get(n, 0) == npath]
    return [len(seglen), npath, round(a, 4), round(b, 4), out, len(one), sum(seglen[n] for n in one), sum(seglen.values())]
def run(r):
    c = r.split('_')[0]
    return [r] + stats(f'{W}/cosigt-run/results/odgi/view/{c}/{r}/{r}.gfa.gz') + stats(f'{F}/graph/{r}/g.gfa')
if __name__ == '__main__':
    regions = [l.strip() for l in open(f'{W}/cosigt-mode/regions.txt')]
    log(f'start: {len(regions)} regions')
    h = ['nodes', 'paths', 'q1', 'q3', 'cov_outliers', 'nodes_all_paths_once', 'bp_all_paths_once', 'bp']
    with open(sys.argv[1], 'w') as o, ProcessPoolExecutor(32) as ex:
        o.write('\t'.join(['region'] + ['pggb_' + x for x in h] + ['impg_' + x for x in h]) + '\n')
        for row in ex.map(run, regions):
            o.write('\t'.join(map(str, row)) + '\n')
    log('end')
