#!/usr/bin/env python3
"""Convert COSIGT genotyper calls on the impg yeast region graphs (02-yeast-cosigt.sh) to mosaic rows for genotype_score.py:
phase, label, S288C#0#chrom, start, end, contig, start, end, strand. A called haplotype is a graph path CONTIG:START-END
(impg query interval), scored as that whole interval on the + strand. Missing call file = NO_CALL (logged).
Usage: 05-cosigt-mosaic.py DIR REGIONS.bed SAMPLE > MOSAIC.tsv"""
import os, sys, time
d0, bed, s = sys.argv[1:4]
def log(m): print(f"[{time.strftime('%F %T %Z')}] cosigt_mosaic: {m}", file=sys.stderr, flush=True)
n = nocall = 0
for l in open(bed):
    c, st, en = l.split('\t')[:3]; r = f'{c}_{st}_{en}'; p = f'{d0}/{r}/{s}/{r}/{r}.cosigt_genotype.tsv'
    if not os.path.exists(p): nocall += 1; log(f'{s} {r}: NO_CALL, no {p}'); continue
    rows = [x.rstrip('\n').split('\t') for x in open(p) if x.strip() and not x.startswith('#')]
    if len(rows) != 1 or len(rows[0]) != 4: raise SystemExit(f'{p}: expected one call row with 4 fields, got {rows}')
    for ph, h in enumerate(rows[0][1:3]):
        ctg, iv = h.rsplit(':', 1); a, b = iv.split('-')
        print(f'{ph}\t{r}\tS288C#0#{c}\t{st}\t{en}\t{ctg}\t{a}\t{b}\t+')
    n += 1
log(f'{s}: {n} regions called, {nocall} NO_CALL')
