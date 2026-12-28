#!/usr/bin/env python3
"""Spell every P-line path of a GFA as FASTA (segments in path order, '-' reverse complemented).
Usage: gfa_paths.py GRAPH.gfa > PATHS.fa"""
import sys
seg, paths = {}, []
for l in open(sys.argv[1]):
    f = l.rstrip('\n').split('\t')
    if f[0] == 'S': seg[f[1]] = f[2]
    elif f[0] == 'P': paths.append((f[1], f[2]))
    elif f[0] == 'W': raise SystemExit(f'{sys.argv[1]}: W-lines are not handled')
rc = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
for name, walk in paths:
    s = ''.join(seg[x[:-1]] if x[-1] == '+' else seg[x[:-1]][::-1].translate(rc) for x in walk.split(','))
    print(f'>{name}\n{s}')
print(f'gfa_paths: {len(seg)} segments, {len(paths)} paths', file=sys.stderr)
