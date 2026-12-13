#!/usr/bin/env python3
"""Convert the third path's calls (impg genotype cos --graph, one <SAMPLE>.cos.tsv per region) to mosaic rows for
genotype_score.py and cosigt_qv.py: phase, label, S288C#0#chrom, start, end, contig, start, end, strand.
A call's 'regions' field lists, per haplotype, PATH:a-b(strand) with PATH = CONTIG:START-END (the graph path of an impg
query interval), so the called interval is CONTIG:START+a-START+b. A region without a done file (graph_region.sh failed)
or without a call row, or with impg's NO_CALL row (regions '.', impg #431), is logged as NO_CALL.
Copy of genotype-genes/graph_to_mosaic.py plus the NO_CALL row.
Usage: graph_to_mosaic.py GRAPH_SET_DIR REGIONS.bed SAMPLE [SUFFIX, default cos] > MOSAIC.tsv (reads <SAMPLE>.<SUFFIX>.tsv)"""
import os, sys, time
gdir, bed, sample = sys.argv[1:4]; suf = sys.argv[4] if len(sys.argv) > 4 else 'cos'
def log(m): print(f"[{time.strftime('%F %T %Z')}] graph_to_mosaic: {m}", file=sys.stderr, flush=True)
n = nocall = 0
for l in open(bed):
    c, s, e = l.split('\t')[:3]; r = f'{c}_{s}_{e}'; d = f'{gdir}/{r}'
    if not os.path.exists(f'{d}/done'): nocall += 1; log(f'{sample} {r}: NO_CALL, graph_region.sh did not finish'); continue
    rows = [x.rstrip('\n').split('\t') for x in open(f'{d}/{sample}.{suf}.tsv') if x.strip()]
    if not rows: nocall += 1; log(f'{sample} {r}: NO_CALL, no read aligned to the region graph'); continue
    hdr = next(x for x in rows if x[0] == '#rank'); calls = [x for x in rows if not x[0].startswith('#')]
    if not calls: nocall += 1; log(f'{sample} {r}: NO_CALL, no call row'); continue
    if calls[0][hdr.index('regions')] == '.': nocall += 1; log(f'{sample} {r}: NO_CALL row written by impg'); continue
    regs = calls[0][hdr.index('regions')].split(',')
    if len(regs) != 2: raise SystemExit(f'{d}/{sample}.{suf}.tsv: {len(regs)} haplotypes, expected 2')
    for ph, x in enumerate(regs):
        path, iv = x.rsplit(':', 1); a, rest = iv.split('-'); b, st = rest.rstrip(')').split('(')
        ctg, piv = path.rsplit(':', 1); ps = int(piv.split('-')[0])
        print(f'{ph}\t{r}\tS288C#0#{c}\t{s}\t{e}\t{ctg}\t{ps + int(a)}\t{ps + int(b)}\t{st}')
    n += 1
log(f'{sample}: {n} regions called, {nocall} NO_CALL')
