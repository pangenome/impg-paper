#!/usr/bin/env python3
"""Compare the records of impg gfa2vcf (povu) and vg deconstruct on one graph. Usage: 16-vcf-vs-vg.py IMPG.vcf VG.vcf [N]
A record is keyed by (POS, REF, sorted ALTs); the CHROM names differ between the tools (vg drops the path range) and are
ignored, both VCFs being on one reference path. Prints counts (records, shared, only in each) and up to N records only in each.
Mixed sites: records whose ALTs differ in length from REF in different ways (SNV/MNP next to an indel), the case povu
rejected before pangenome/povu#36."""
import sys
def recs(f):
    out = {}
    for l in open(f):
        if l.startswith('#'): continue
        c = l.rstrip('\n').split('\t')
        out[(int(c[1]), c[3], tuple(sorted(c[4].split(','))))] = c[2]
    return out
def mixed(k):
    kinds = {('sub' if len(a) == len(k[1]) else 'indel') for a in k[2]}
    return len(kinds) > 1
a, b = recs(sys.argv[1]), recs(sys.argv[2]); n = int(sys.argv[3]) if len(sys.argv) > 3 else 5
sa, sb = set(a), set(b)
print(f'impg {len(a)} records ({sum(map(mixed, a))} mixed), vg {len(b)} ({sum(map(mixed, b))} mixed); shared {len(sa & sb)} '
      f'({sum(map(mixed, sa & sb))} mixed); only impg {len(sa - sb)}, only vg {len(sb - sa)}')
for name, only, src in (('only impg', sorted(sa - sb), a), ('only vg', sorted(sb - sa), b)):
    for k in only[:n]: print(f'  {name}: POS {k[0]} REF {k[1]} ALT {",".join(k[2])} ID {src[k]}')
