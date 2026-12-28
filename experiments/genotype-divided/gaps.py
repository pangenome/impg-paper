#!/usr/bin/env python3
"""Bases that miss between the contigs of every divided haplotype, from the DIVIDED lines of the trial build. Usage: gaps.py FILE...  (*.divided.tsv)
gap = largest stretch of the region, on the reference, that no contig of the haplotype covers between its first and its last contig. ends = bases of the contigs that lie past their last anchor inside the region, unaligned."""
import re, sys, os
print('set', 'region', 'length', 'haplotype', 'contigs', 'gap', 'covered', sep='\t')
for f in sys.argv[1:]:
    seen = set()
    for l in open(f):
        _, r, h, p = l.rstrip('\n').split('\t'); s, e = map(int, r.rsplit(':', 1)[1].split('-'))
        if (r, h, p) in seen: continue
        seen.add((r, h, p)); P = sorted(tuple(map(int, x.rsplit(',', 1)[1].split('-'))) for x in p.split(';')); end, gap = P[0][1], 0
        for a, b in P[1:]: gap = max(gap, a - end); end = max(end, b)
        print(os.path.basename(f).replace('.divided.tsv', ''), r, e - s, h, len(P), gap, f'{(sum(b - a for a, b in P)) / (e - s):.3f}', sep='\t')
