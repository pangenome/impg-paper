#!/usr/bin/env python3
"""Convert COSIGT calls to the mosaic rows genotype_score.py reads.
Usage: cosigt_to_mosaic.py RESULTS_DIR SAMPLE REGIONS.bed PANSN_PREFIX > MOSAIC.tsv
For each region (chrom, start, end, label) reads RESULTS_DIR/cosigt/SAMPLE/<chrom>/<chrom>_<start>_<end>/<...>.cosigt_genotype.tsv
(columns #sample.id, haplotype.1, haplotype.2, ...; haplotype names are allele FASTA names CONTIG:START-END) and writes
phase (0 = haplotype.1, 1 = haplotype.2), partition (region label), window PANSN_PREFIX+chrom, start, end, path, path start, path end.
A region without that file (COSIGT stopped before genotyping it, e.g. no assembly spans its flanks) is logged as NO_CALL."""
import os, sys, time
res, sample, bed, pansn = sys.argv[1:5]
def log(m): print(f"[{time.strftime('%F %T %Z')}] cosigt_to_mosaic: {m}", file=sys.stderr, flush=True)
n = nocall = 0
for l in open(bed):
    if l.startswith('#'): continue
    c, s, e, lab = l.rstrip('\n').split('\t')[:4]
    r = f'{c}_{s}_{e}'
    f = f'{res}/cosigt/{sample}/{c}/{r}/{r}.cosigt_genotype.tsv'
    if not os.path.exists(f):
        nocall += 1; log(f'{sample} {r}: NO_CALL, {f} does not exist'); continue
    rows = [x.rstrip('\n').split('\t') for x in open(f)]
    hdr, call = rows[0], rows[1]
    for ph, col in enumerate(('haplotype.1', 'haplotype.2')):
        name = call[hdr.index(col)]
        path, iv = name.rsplit(':', 1); ps, pe = iv.split('-')
        print(f'{ph}\t{lab}\t{pansn}{c}\t{s}\t{e}\t{path}\t{int(ps)}\t{int(pe)}')
    n += 1
    log(f'{sample} {r}: {call[hdr.index("haplotype.1")]} {call[hdr.index("haplotype.2")]} cosine {call[hdr.index("cosine.similarity")]}')
log(f'{sample}: {n} regions called, {nocall} NO_CALL')
