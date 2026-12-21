#!/usr/bin/env python3
"""Y7 and Y8 from one yeast235/07-fig5.sh output directory (Fig. 5 uses fastga.none.paf).
Y7: impg depth whole-pangenome distribution (depth.summary.txt, 'Pangenome-wide' block, every base once): bp per number of
samples with a homolog, and three classes of N samples: all (= N), most (> N/2 and < N), few (<= N/10, depth 1 included).
Y8: phr.tsv of phr_count.py: sequence ends with a PHR, their lengths, and the ends per chromosome arm.
Usage: y78-summary.py FIG5_LABEL_DIR OUT_PREFIX   (writes OUT_PREFIX.y7.depth.tsv, .y7.classes.tsv, .y8.phr.tsv, .y8.arms.tsv)"""
import collections, re, statistics, sys, time
def log(m): print(f"[{time.strftime('%F %T %Z')}] y78-summary: {m}", file=sys.stderr, flush=True)
D, P = sys.argv[1:3]
txt = open(f'{D}/depth.summary.txt').read()
blk = txt[txt.index('Pangenome-wide'):]
tot = int(re.search(r'Total pangenome bases: (\d+)', blk).group(1))
dep = {int(a): int(b) for a, b in re.findall(r'depth=(\d+): (\d+) bp', blk)}
if sum(dep.values()) != tot: sys.exit(f'depth bins sum {sum(dep.values())} != total {tot}')
N = int(re.search(r'Found (\d+) samples', open(f'{D}/depth.log').read()).group(1))   # samples given to impg depth
if max(dep) > N: sys.exit(f'depth {max(dep)} > {N} samples')
log(f'{D}: {tot} pangenome bp, depth 1..{N}')
with open(f'{P}.y7.depth.tsv', 'w') as o:
    o.write('depth\tbp\tfraction\n')
    for d in sorted(dep): o.write(f'{d}\t{dep[d]}\t{dep[d] / tot:.4f}\n')
cls = {'all': lambda d: d == N, 'most': lambda d: N / 2 < d < N, 'few': lambda d: d <= N / 10, 'private': lambda d: d == 1}
with open(f'{P}.y7.classes.tsv', 'w') as o:
    o.write('class\tdepth_min\tdepth_max\tbp\tfraction\ttotal_bp\tsamples\n')
    for c, f in cls.items():
        ds = [d for d in dep if f(d)]; bp = sum(dep[d] for d in ds)
        o.write(f'{c}\t{min(ds)}\t{max(ds)}\t{bp}\t{bp / tot:.4f}\t{tot}\t{N}\n'); log(f'Y7 {c}: depth {min(ds)}-{max(ds)}, {bp} bp ({bp / tot:.4f})')
rows = [l.rstrip('\n').split('\t') for l in open(f'{D}/phr.tsv')]
h, rows = rows[0], rows[1:]
ph = [dict(zip(h, r)) for r in rows if r[h.index('region_start')] != '.']
L = sorted(int(r['region_end']) - int(r['region_start']) for r in ph)
haps = {'#'.join(r[0].split('#')[:2]) for r in rows}
with open(f'{P}.y8.phr.tsv', 'w') as o:
    o.write('ends\tends_with_phr\thaplotypes\thaplotypes_with_phr\tbp\tlen_min\tlen_median\tlen_max\n')
    o.write(f"{len(rows)}\t{len(ph)}\t{len(haps)}\t{len({'#'.join(r['seq'].split('#')[:2]) for r in ph})}\t{sum(L)}\t{min(L, default=0)}\t{statistics.median(L) if L else 0}\t{max(L, default=0)}\n")
arm = collections.Counter((r[h.index('self_chr')], r[h.index('arm')]) for r in rows)
armp = collections.defaultdict(list)
for r in ph: armp[(r['self_chr'], r['arm'])].append(int(r['region_end']) - int(r['region_start']))
partners = collections.defaultdict(collections.Counter)
for r in ph:
    for c in r['chrs_involved'].split(','):
        if c != r['self_chr']: partners[(r['self_chr'], r['arm'])][c] += 1
with open(f'{P}.y8.arms.tsv', 'w') as o:
    o.write('chrom\tarm\tends\tends_with_phr\tlen_median\tlen_max\tpartner_chromosomes\n')
    for k in sorted(arm):
        v = armp.get(k, [])
        o.write(f"{k[0]}\t{k[1]}\t{arm[k]}\t{len(v)}\t{statistics.median(v) if v else 0}\t{max(v, default=0)}\t{','.join(f'{c}:{n}' for c, n in partners[k].most_common()) or '.'}\n")
log(f'Y8: {len(ph)} of {len(rows)} sequence ends with a PHR, {sum(L)} bp, lengths {L[:3]}..{L[-3:]}')
