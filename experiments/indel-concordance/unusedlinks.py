#!/usr/bin/env python3
"""GFA links that no path step pair uses, with the reference positions of their two nodes (first step of the reference path, or the
reference anchor of the nearest step of any path for nodes off the reference). Usage: unusedlinks.py GFA REFPATH > unused.tsv"""
import sys, collections
gfa, ref = sys.argv[1], sys.argv[2]
L, P, links = {}, {}, []
for l in open(gfa):
    if l[0] == 'S': a = l.split('\t', 3); L[a[1]] = len(a[2].rstrip('\n'))
    elif l[0] == 'L': a = l.split('\t'); links.append((a[1], a[2], a[3], a[4]))
    elif l[0] == 'P': a = l.split('\t'); P[a[1]] = [(s[:-1], s[-1]) for s in a[2].split(',')]
flip = {'+': '-', '-': '+'}
used = set()
for st in P.values():
    for (a, x), (b, y) in zip(st, st[1:]): used.add((a, x, b, y)); used.add((b, flip[y], a, flip[x]))
rpos, o = {}, 0
for n, x in P[ref]: rpos.setdefault(n, o + 1); o += L[n]
anc = {}  # node off the reference -> reference position of the last reference step before it in some path
for st in P.values():
    last = None
    for n, x in st:
        if n in rpos: last = rpos[n]
        elif last is not None: anc.setdefault(n, last)
un = [k for k in links if k not in used]
print(f'#links {len(links)}, used by a path {len(links) - len(un)}, unused {len(un)}', file=sys.stderr)
print('from\tfrom_orient\tto\tto_orient\tfrom_refpos\tto_refpos\tfrom_on_ref\tto_on_ref')
for a, x, b, y in un:
    print(a, x, b, y, rpos.get(a, anc.get(a, 'NA')), rpos.get(b, anc.get(b, 'NA')), a in rpos, b in rpos, sep='\t')
