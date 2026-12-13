#!/usr/bin/env python3
"""For each gap pair of gapsource.py SITES.tsv, is the same indel (same kind and size, within W=10 bp) in the same
haplotype's VCF of another graph? Prints, per source, the gap pairs, how many are still there, and how many of the
others the other graph aligns the haplotype at (OTHER_HAPDIR/impg.cov/<haplotype>.bed, gfacov.py).
Usage: sitecheck.py SITES.tsv OTHER_HAPDIR   (OTHER_HAPDIR/impg/<haplotype>.vcf, as hapvcf.py writes)"""
import sys, collections
W = 10
kind = lambda r, a: 'ins' if len(a) > len(r) else 'del'
recs = {}
def has(h, pos, k, n):
    if h not in recs:
        recs[h] = [(int(f[1]), f[3], f[4]) for f in (l.split('\t', 6) for l in open(f'{sys.argv[2]}/impg/{h}.vcf') if l[0] != '#')]
    return any(abs(p - pos) <= W and kind(r, a) == k and abs(len(a) - len(r)) == n for p, r, a in recs[h])
cov = {}
def covered(h, pos):
    if h not in cov: cov[h] = [(int(b), int(c)) for _, b, c in (l.split() for l in open(f'{sys.argv[2]}/impg.cov/{h}.bed'))]
    return any(b < pos <= c for b, c in cov[h])
tot, kept, gone_cov = collections.Counter(), collections.Counter(), collections.Counter()
for l in open(sys.argv[1]):
    pos, r, a, n, h, s = l.rstrip('\n').split('\t')
    tot[s] += 1; k = has(h, int(pos), kind(r, a), int(n)); kept[s] += k; gone_cov[s] += (not k) and covered(h, int(pos))
print('source\tgap_pairs\tstill_in_other_graph\tgone_haplotype_aligned_there')
for s in tot: print(f'{s}\t{tot[s]}\t{kept[s]}\t{gone_cov[s]}')
print(f'total\t{sum(tot.values())}\t{sum(kept.values())}\t{sum(gone_cov.values())}')
