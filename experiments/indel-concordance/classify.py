#!/usr/bin/env python3
"""Classify the indels found by one tool only (strict site-level comparison). Usage: classify.py HAPDIR TRUTHDIR CMP_ONLY.tsv TOOL OUT_PREFIX
TOOL = impg (CMP_ONLY = cmp.strict.only_a.tsv) or pggb (only_b). For each indel and each haplotype carrying it (HAPDIR/TOOL/HAP.vcf):
  eq: rtg vcfeval pi (PGGB baseline, impg calls) matched it, so the other tool has the same haplotype sequence;
  mm2: the minimap2 calls of the haplotype (TRUTHDIR/HAP.vcf) have an indel of the same kind (ins or del) and size within W bp
       ('same'), or not ('none'), or the position is outside the minimap2 intervals of the haplotype ('no_mm2');
  oth: the other tool has the same indel within W bp ('shifted'), has a record of the haplotype longer than 50 bp spanning
       the position ('long_allele'), does not align the haplotype here ('unaligned', outside its graph coverage), or none;
  pair: the tool itself has an indel of the opposite kind within W bp in the haplotype (a gap pair that can stand for mismatches).
Class of an indel = class of its best haplotype, in the order of RANK below. Writes OUT_PREFIX.tsv (one row per indel with
every haplotype's features) and prints the class counts by size."""
import sys, gzip, os, collections, bisect
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare import size_bin
H, T, only, tool, pre = sys.argv[1:6]; W = 10
other = 'pggb' if tool == 'impg' else 'impg'
def recs(p):
    out = []
    for l in (gzip.open(p, 'rt') if p.endswith('.gz') else open(p)):
        if l[0] != '#':
            f = l.split('\t', 6); out.append((int(f[1]), f[3].upper(), f[4].upper()))
    return sorted(out)
def bed(p): return sorted((int(a), int(b)) for _, a, b in (l.split() for l in open(p)))
def inbed(iv, p):
    i = bisect.bisect_right(iv, (p - 1, float('inf'))) - 1
    return i >= 0 and iv[i][0] <= p - 1 < iv[i][1]
kind = lambda r, a: 'ins' if len(a) > len(r) else 'del' if len(a) < len(r) else 'sub'
def near(rs, pos, k, n):  # an indel of kind k and size n (n None: any size) within W bp
    i = bisect.bisect_left(rs, (pos - W,))
    while i < len(rs) and rs[i][0] <= pos + W:
        q, r, a = rs[i]
        if kind(r, a) == k and (n is None or abs(len(a) - len(r)) == n): return True
        i += 1
    return False
def spans_long(rs, pos):
    i = bisect.bisect_right(rs, (pos, 'Z')) - 1
    while i >= 0 and i > bisect.bisect_right(rs, (pos, 'Z')) - 400:  # records start at most 400 entries before
        q, r, a = rs[i]
        if max(len(r), len(a)) > 50 and q <= pos <= q + len(r): return True
        i -= 1
    return False
haps = [l.strip() for l in open(f'{H}/haplotypes.txt')]
D = {}
for h in haps:
    D[h] = dict(own=recs(f'{H}/{tool}/{h}.vcf'), oth=recs(f'{H}/{other}/{h}.vcf'), mm2=recs(f'{T}/{h}.vcf'),
                eq=set(recs(f'{H}/eval/pi.{h}/' + ('tp' if tool == 'impg' else 'tp-baseline') + '.vcf.gz')),
                mm2bed=bed(f'{T}/{h}.raw.bed'), othcov=bed(f'{H}/{other}.cov/{h}.bed'))
    D[h]['ownset'] = set(D[h]['own'])
RANK = ['representation (vcfeval equivalent)', 'representation (same indel shifted)', 'real: other tool aligns here, misses it',
        'real: other tool writes a long allele here', 'real: other tool does not align here',
        'not in minimap2: gap pair in this tool', 'not in minimap2: other', 'no minimap2 alignment: other tool aligns here',
        'no minimap2 alignment: other tool does not align here', 'not in any haplotype']
def cls(h, k):
    d, (pos, r, a) = D[h], k; kd, n = kind(r, a), abs(len(a) - len(r))
    if k in d['eq']: return RANK[0]
    if near(d['oth'], pos, kd, n): return RANK[1]
    aligned = inbed(d['othcov'], pos)
    if not inbed(d['mm2bed'], pos): return RANK[7] if aligned else RANK[8]
    if near(d['mm2'], pos, kd, n):
        return RANK[4] if not aligned else RANK[3] if spans_long(d['oth'], pos) else RANK[2]
    return RANK[5] if near(d['own'], pos, 'del' if kd == 'ins' else 'ins', None) else RANK[6]
rows = []
for l in open(only):
    pos, ref, alt, t, n = l.rstrip('\n').split('\t')
    if t != 'indel': continue
    k = (int(pos), ref, alt); hs = [(h, cls(h, k)) for h in haps if k in D[h]['ownset']]
    best = min((RANK.index(c) for _, c in hs), default=len(RANK) - 1)
    rows.append((int(pos), ref, alt, int(n), kind(ref, alt), RANK[best], ';'.join(f'{h}:{RANK.index(c)}' for h, c in hs)))
with open(f'{pre}.tsv', 'w') as o:
    o.write('pos\tref\talt\tsize\tkind\tclass\thaplotypes_class_index\n')
    for r in rows: o.write('\t'.join(map(str, r)) + '\n')
bins = ['1', '2-5', '6-20', '21-50', '>50']
cnt = collections.Counter((r[5], size_bin(r[3])) for r in rows)
print('class\t' + '\t'.join(f'size_{b}' for b in bins) + '\ttotal')
for c in RANK:
    v = [cnt[(c, b)] for b in bins]
    if sum(v): print(f'{c}\t' + '\t'.join(map(str, v)) + f'\t{sum(v)}')
print('total\t' + '\t'.join(str(sum(cnt[(c, b)] for c in RANK)) for b in bins) + f'\t{len(rows)}')
