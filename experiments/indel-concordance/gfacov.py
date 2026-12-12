#!/usr/bin/env python3
"""Reference intervals that each haplotype shares with the reference path in a GFA. Usage: gfacov.py GRAPH.gfa REF_PATH GAP OUTDIR
A reference position is covered by haplotype H (SAMPLE#HAP, all its contigs together) when the reference node there is
also a node of a path of H. Covered intervals closer than GAP bp are merged (the variant nodes between two shared nodes
are not shared). Writes OUTDIR/H.bed (CHROM = REF_PATH) for every haplotype but the reference, and prints bp per haplotype."""
import sys, collections, os
gfa, ref, gap, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
os.makedirs(out, exist_ok=True)
seglen, paths = {}, {}
for l in open(gfa):
    if l[0] == 'S':
        f = l.split('\t', 3); seglen[f[1]] = len(f[2].rstrip('\n'))
    elif l[0] == 'P':
        f = l.split('\t'); paths[f[1]] = [s[:-1] for s in f[2].split(',')]
if ref not in paths: sys.exit(f'{gfa}: no path {ref}')
nodes = collections.defaultdict(set)
for name, steps in paths.items():
    if name == ref: continue
    nodes['#'.join(name.split('#')[:2])].update(steps)
print('haplotype\tcovered_bp\tintervals')
for hap in sorted(nodes):
    iv, pos = [], 0
    for s in paths[ref]:
        n = seglen[s]
        if s in nodes[hap]:
            if iv and pos - iv[-1][1] <= gap: iv[-1][1] = pos + n
            else: iv.append([pos, pos + n])
        pos += n
    with open(f'{out}/{hap}.bed', 'w') as o:
        for a, b in iv: o.write(f'{ref}\t{a}\t{b}\n')
    print(f'{hap}\t{sum(b - a for a, b in iv)}\t{len(iv)}')
