#!/usr/bin/env python3
"""Per sequence: bp covered by no PAF record (as query or as target). Usage: 69-paf-unaligned.py FASTA.fai PAF LABEL > TSV"""
import sys, collections

fai, paf, label = sys.argv[1:4]
size = {l.split('\t')[0]: int(l.split('\t')[1]) for l in open(fai)}
iv = collections.defaultdict(list)
for l in open(paf):
    c = l.split('\t', 9)
    iv[c[0]].append((int(c[2]), int(c[3]))); iv[c[5]].append((int(c[7]), int(c[8])))
unk = set(iv) - set(size)
if unk: raise SystemExit(f'PAF sequences not in {fai}: {sorted(unk)}')
print('label\tsequence\tlength\tunaligned_bp')
for s, n in size.items():
    cov, end = 0, 0
    for a, b in sorted(iv.get(s, [])):
        if b > end: cov += b - max(a, end); end = b
    print(f'{label}\t{s}\t{n}\t{n - cov}')
