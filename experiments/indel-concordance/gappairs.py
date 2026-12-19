#!/usr/bin/env python3
"""Per haplotype, the indels of a graph VCF (hap/impg/HAP.vcf of 03-hapeval.sh: strict-normalized, GT 1 records) against the
minimap2 calls (truth/HAP.vcf of 02-truth.sh), on the bases where minimap2 has one alignment (truth/HAP.raw.bed).
An indel is 'truth' if minimap2 has an indel of the same type and length within W bp, 'gap_pair' if the same haplotype also has
an indel of the opposite type and the same length within W bp (an insertion plus a deletion that together replace bases, as a
substitution would), else 'other'. Usage: gappairs.py SCDIR LABEL [W]   Prints: label hap graph_indels truth gap_pair other truth_indels"""
import sys, os, glob
d, lab = sys.argv[1], sys.argv[2]; W = int(sys.argv[3]) if len(sys.argv) > 3 else 10
def indels(f):
    r = []
    for l in open(f):
        if l[0] == '#': continue
        c = l.split('\t'); p, a, b = int(c[1]), c[3], c[4]
        if len(a) == len(b) or ',' in b: continue
        r.append((p, 'del' if len(a) > len(b) else 'ins', abs(len(a) - len(b))))
    return r
def bed(f):
    return [(int(c[1]), int(c[2])) for c in (l.split('\t') for l in open(f))]
print('label\thap\tgraph_indels\ttruth\tgap_pair\tother\ttruth_indels')
tot = [0] * 5
for f in sorted(glob.glob(f'{d}/hap/impg/*.vcf')):
    h = os.path.basename(f)[:-4]
    if h.startswith('S288C'): continue
    iv = bed(f'{d}/truth/{h}.raw.bed'); inb = lambda p: any(s < p <= e for s, e in iv)
    g = [x for x in indels(f) if inb(x[0])]; t = [x for x in indels(f'{d}/truth/{h}.vcf') if inb(x[0])]
    k = [0, 0, 0]
    for p, ty, n in g:
        if any(abs(p - q) <= W and ty == u and n == m for q, u, m in t): k[0] += 1
        elif any(abs(p - q) <= W and ty != u and n == m for q, u, m in g): k[1] += 1
        else: k[2] += 1
    row = [len(g)] + k + [len(t)]; tot = [a + b for a, b in zip(tot, row)]
    print('\t'.join(map(str, [lab, h] + row)))
print('\t'.join(map(str, [lab, 'all'] + tot)))
