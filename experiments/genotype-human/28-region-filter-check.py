#!/usr/bin/env python3
"""COSIGT's region filter in Python on impg query output, against COSIGT's own BEDPEs.
COSIGT (impg.smk): impg 0.3.3 query -b REGION > bedpe; bedtools intersect -v -wa against the flagger blacklist (query
side, any overlap); bedtools sort; bedpe_merge_filter.sh (rows with the same query and target merge when the next start
is at most 200,000 after the current end; a merged row is kept if its target covers START..START+1000 and END-1000..END).
Per region: current impg query -o bedpe --no-merge, then the same three steps here; rows compared as sets with COSIGT's
unfiltered, noblck and filtered BEDPEs. Writes OUT.tsv: region, then rows impg/cosigt/common for each of the 3 stages.
Usage: IMPG=... 28-region-filter-check.py OUT.tsv (lambda01)"""
import bisect, gzip, os, subprocess, sys, time
from concurrent.futures import ProcessPoolExecutor
W = '/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-human'; F = '/moosefs/guarracino/impg-paper/genotype-human-full'
R = f'{W}/cosigt-run/results'; B = os.environ['IMPG']
def log(m): print(f'[{time.strftime("%FT%T")}] 28-region-filter-check: {m}', file=sys.stderr, flush=True)
BL = {}
for l in open(f'{R}/metadata/flagger/flagger_blacklist.bed'):
    c, s, e = l.split()[:3]; BL.setdefault(c, []).append((int(s), int(e)))
for v in BL.values(): v.sort()
BLMAXLEN = {c: max(e - s for s, e in v) for c, v in BL.items()}
def blacklisted(c, s, e):
    v = BL.get(c)
    if not v: return False
    i = bisect.bisect_left(v, (s - BLMAXLEN[c], 0))
    return any(bs < e and be > s for bs, be in v[i:bisect.bisect_left(v, (e, 0))])
def rows(path):
    return [l.split('\t')[:6] for l in gzip.open(path, 'rt').read().splitlines() if l]
def key(r): return tuple(r[:6])
def merge_filter(rs, region, d=200000, flank=1000):
    ts, te = map(int, region.split('_')[-2:]); out = []; cur = None
    def flush():
        if cur and cur[4] <= ts and cur[5] >= ts + flank and cur[4] <= te - flank and cur[5] >= te: out.append(cur)
    for q, qs, qe, t, s, e in rs:
        qs, qe, s, e = int(qs), int(qe), int(s), int(e)
        if cur and q == cur[0] and t == cur[3] and qs <= cur[2] + d:
            cur = [q, min(cur[1], qs), max(cur[2], qe), t, min(cur[4], s), max(cur[5], e)]
        else:
            flush(); cur = [q, qs, qe, t, s, e]
    flush(); return [list(map(str, r)) for r in out]
def run(r):
    c = r.split('_')[0]; ts, te = r.split('_')[-2:]
    p = subprocess.run([B, 'query', '-a', f'{R}/minimap2/{c}/{c}.paf.gz', '-i', f'{F}/impg-index/{c}.impg', '-r', f'grch38#1#{c}:{ts}-{te}',
                        '-o', 'bedpe', '--no-merge', '-t', '1'], capture_output=True, text=True, check=True)
    raw = [l.split('\t')[:6] for l in p.stdout.splitlines() if l]
    nob = sorted((x for x in raw if not blacklisted(x[0], int(x[1]), int(x[2]))), key=lambda x: (x[0], int(x[1]), int(x[2])))
    fil = merge_filter(nob, r)
    res = [r]
    for mine, f in ((raw, 'bedpe'), (nob, 'noblck.bedpe'), (fil, 'noblck.merged.filtered.bedpe')):
        a = set(map(key, mine)); b = set(map(key, rows(f'{R}/impg/{c}/{r}/{r}.{f}.gz'))); res += [len(a), len(b), len(a & b)]
    return res
if __name__ == '__main__':
    regions = [l.strip() for l in open(f'{W}/cosigt-mode/regions.txt')]
    log(f'start: {len(regions)} regions, impg {B}, blacklist {sum(map(len, BL.values()))} intervals')
    with open(sys.argv[1], 'w') as o, ProcessPoolExecutor(int(os.environ.get('THREADS', 8))) as ex:
        o.write('region\traw_impg\traw_cosigt\traw_common\tnoblck_impg\tnoblck_cosigt\tnoblck_common\tfiltered_impg\tfiltered_cosigt\tfiltered_common\n')
        for row in ex.map(run, regions): o.write('\t'.join(map(str, row)) + '\n')
    log('end')
