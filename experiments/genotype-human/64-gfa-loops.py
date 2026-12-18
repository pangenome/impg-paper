#!/usr/bin/env python3
# Graph size and loops of a GFA: nodes, node bp, links, paths, loop nodes (traversed more than once by at least one path), their bp,
# and the extra path bp they cause (sum over paths of (traversals - 1) x node length). Usage: 64-gfa-loops.py GFA LABEL   (one TSV row)
import sys, collections
gfa, lab = sys.argv[1:3]; seg = {}; links = 0; loop = set(); extra = 0; npath = 0
for l in open(gfa):
    f = l.rstrip('\n').split('\t')
    if f[0] == 'S': seg[f[1]] = len(f[2])
    elif f[0] == 'L': links += 1
    elif f[0] == 'P':
        npath += 1; c = collections.Counter(s[:-1] for s in f[2].split(','))
        for n, k in c.items():
            if k > 1: loop.add(n); extra += (k - 1) * seg[n]
lbp = sum(seg[n] for n in loop)
print(f'{lab}\t{len(seg)}\t{sum(seg.values())}\t{links}\t{npath}\t{len(loop)}\t{lbp}\t{extra}')
print(f'{lab}: {len(seg)} nodes, {sum(seg.values())} bp, {links} links, {npath} paths, loop nodes {len(loop)} ({lbp} bp), extra path bp from loops {extra}', file=sys.stderr)
