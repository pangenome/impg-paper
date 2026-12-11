#!/usr/bin/env python3
"""Per partner haplotype, bp of one sequence covered by alignments with it (union of intervals, either PAF side), the
number of records, and the matches-weighted identity (PAF col 10 / col 11). Usage: paf_cover.py PAF SEQ > OUT.tsv"""
import collections, sys
paf, seq = sys.argv[1:3]
hap = lambda s: '#'.join(s.split('#')[:2])
iv, n, mt, bl = collections.defaultdict(list), collections.Counter(), collections.Counter(), collections.Counter()
for l in open(paf):
    f = l.split('\t', 12)
    for me, other, s, e in ((f[0], f[5], 2, 3), (f[5], f[0], 7, 8)):
        if me == seq and hap(other) != hap(seq):
            h = hap(other); iv[h].append((int(f[s]), int(f[e]))); n[h] += 1; mt[h] += int(f[9]); bl[h] += int(f[10])
print('partner\trecords\tcovered_bp\tidentity')
for h in sorted(iv):
    tot, ce = 0, -1
    for s, e in sorted(iv[h]):
        if e > ce: tot += e - max(s, ce); ce = e
    print(f'{h}\t{n[h]}\t{tot}\t{mt[h] / bl[h]:.4f}')
