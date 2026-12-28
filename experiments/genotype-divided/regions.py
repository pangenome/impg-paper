#!/usr/bin/env python3
"""Regions where two versions of impg genotype give other rows for one person: other candidates, contigs or similarities. Usage: regions.py SCAN_DIR V1 V2 ; writes SCAN_DIR/SET.changed.txt for human-run.py and human-count.py"""
import sys, glob
from collections import defaultdict
D, a, b = sys.argv[1:]
def load(v, s):
    R = defaultdict(set)
    for i in range(1, 23):
        n = open(f'{D}/{v}.{s}.chr{i}.done').read().strip()
        if n == 'none': continue
        if n != '0': raise SystemExit(f'{v} {s} chr{i}: exit {n}')
        for l in open(f'{D}/{v}.{s}.chr{i}.tsv'):
            if l[0] != '#': x = l.rstrip('\n').split('\t'); R[f"{x[2].split('#')[-1]}_{x[3]}_{x[4]}"].add(tuple(x))
    return R
for s in ('cmrg.hprc', 'cmrg.hgsvc', 'sv.hprc', 'sv.hgsvc'):
    A, B = load(a, s), load(b, s); C = sorted(r for r in A.keys() | B.keys() if A.get(r) != B.get(r)); div = {r for r in B for x in B[r] if ';' in x[10]}
    print(s, 'regions', len(A), len(B), 'other rows', len(C), 'with a divided haplotype', len(div), 'of them outside of the list', len(div - set(C)))
    open(f'{D}/{s}.changed.txt', 'w').write(''.join(r + '\n' for r in C))
