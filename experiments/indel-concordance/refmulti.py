#!/usr/bin/env python3
"""Nodes the reference path steps more than once with a step inside [START, END]: count, bp, and each node with its positions.
Usage: refmulti.py GFA REFPATH START END > refmulti.tsv"""
import sys, collections
gfa, ref, s0, e0 = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
L, steps = {}, None
for l in open(gfa):
    if l[0] == 'S': a = l.split('\t', 3); L[a[1]] = len(a[2].rstrip('\n'))
    elif l[0] == 'P' and l.split('\t', 2)[1] == ref: steps = [s[:-1] for s in l.split('\t')[2].rstrip('\n').split(',')]
pos, o = collections.defaultdict(list), 0
for n in steps: pos[n].append(o + 1); o += L[n]
m = {n: p for n, p in pos.items() if len(p) > 1 and any(s0 <= x <= e0 for x in p)}
print(f'#{len(m)} nodes, {sum(L[n] for n in m)} bp, {sum(1 for p in m.values() if max(p) - min(p) > 1000)} with steps more than 1 kb apart')
print('node\tlength\tpositions')
for n, p in sorted(m.items(), key=lambda x: x[1]): print(n, L[n], ','.join(map(str, p)), sep='\t')
