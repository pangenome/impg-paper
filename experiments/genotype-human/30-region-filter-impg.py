#!/usr/bin/env python3
"""impg query --exclude-bed --pair-merge 200000 --span-flanks 1000 --no-merge -o bedpe (COSIGT's region filter inside
impg) against COSIGT's *.noblck.merged.filtered.bedpe.gz, rows compared as sets on the first 6 columns.
Writes OUT.tsv: region, rows impg, rows COSIGT, rows in common, seconds. Usage: IMPG=... 30-region-filter-impg.py OUT.tsv"""
import gzip, os, subprocess, sys, time
from concurrent.futures import ProcessPoolExecutor
W = '/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-human'; F = '/moosefs/guarracino/impg-paper/genotype-human-full'
R = f'{W}/cosigt-run/results'; B = os.environ['IMPG']
def log(m): print(f'[{time.strftime("%FT%T")}] 30-region-filter-impg: {m}', file=sys.stderr, flush=True)
def run(r):
    c = r.split('_')[0]; ts, te = r.split('_')[-2:]; t0 = time.time()
    p = subprocess.run([B, 'query', '-a', f'{R}/minimap2/{c}/{c}.paf.gz', '-i', f'{F}/impg-index/{c}.impg', '-r', f'grch38#1#{c}:{ts}-{te}',
                        '-o', 'bedpe', '--no-merge', '--exclude-bed', f'{R}/metadata/flagger/flagger_blacklist.bed',
                        '--pair-merge', '200000', '--span-flanks', '1000', '-t', '1'], capture_output=True, text=True, check=True)
    a = {tuple(l.split('\t')[:6]) for l in p.stdout.splitlines() if l}
    b = {tuple(l.split('\t')[:6]) for l in gzip.open(f'{R}/impg/{c}/{r}/{r}.noblck.merged.filtered.bedpe.gz', 'rt').read().splitlines() if l}
    return [r, len(a), len(b), len(a & b), round(time.time() - t0, 2)]
if __name__ == '__main__':
    regions = [l.strip() for l in open(f'{W}/cosigt-mode/regions.txt')]
    log(f'start: {len(regions)} regions, impg {B}')
    with open(sys.argv[1], 'w') as o, ProcessPoolExecutor(8) as ex:
        o.write('region\timpg\tcosigt\tcommon\tseconds\n')
        rows = list(ex.map(run, regions))
        for x in rows: o.write('\t'.join(map(str, x)) + '\n')
    log(f'end: regions identical {sum(x[1] == x[2] == x[3] for x in rows)} of {len(rows)}, rows impg {sum(x[1] for x in rows)}, COSIGT {sum(x[2] for x in rows)}, common {sum(x[3] for x in rows)}')
