#!/usr/bin/env python3
"""Per sequence: bp covered by PAF records whose other sequence is REF (either PAF side). Usage: 71-paf-vs-ref.py FASTA.fai PAF REF LABEL"""
import sys, collections
fai, paf, ref, label = sys.argv[1:5]
size = {l.split('\t')[0]: int(l.split('\t')[1]) for l in open(fai)}
iv = collections.defaultdict(list)
for l in open(paf):
    c = l.split('\t', 9)
    if c[5] == ref: iv[c[0]].append((int(c[2]), int(c[3])))
    if c[0] == ref: iv[c[5]].append((int(c[7]), int(c[8])))
for s, n in size.items():
    if s == ref: continue
    cov, end = 0, 0
    for a, b in sorted(iv.get(s, [])):
        if b > end: cov += b - max(a, end); end = b
    print(f'{label}\t{s}\t{n}\t{cov}')
