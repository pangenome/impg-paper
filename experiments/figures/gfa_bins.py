#!/usr/bin/env python3
"""Bin a sorted GFA along its node order, as odgi viz does. Usage: gfa_bins.py GRAPH.gfa NBINS > bins.tsv
Nodes are laid out by increasing numeric id (impg query -o gfa writes a sorted graph); each node has
bp spread over the bins it overlaps. For each path and bin: depth = bp of the path's steps inside the bin (a node
visited k times counts k times) / bp of the bin. Output: path, bin, start_bp, end_bp, depth (0 = path absent)."""
import collections, sys, time
gfa, nbins = sys.argv[1], int(sys.argv[2])
log = lambda m: print(f"[{time.strftime('%F %T %Z')}] gfa_bins {gfa}: {m}", file=sys.stderr, flush=True)
seglen, paths = {}, []
for line in open(gfa):
    f = line.rstrip('\n').split('\t')
    if f[0] == 'S': seglen[int(f[1])] = len(f[2])
    elif f[0] == 'P': paths.append((f[1], [int(s[:-1]) for s in f[2].split(',')]))
total = sum(seglen.values())
if not seglen or not paths: sys.exit(f'{gfa}: {len(seglen)} segments, {len(paths)} paths')
binof, binbp, off, size = {}, collections.Counter(), 0, total / nbins
for n in sorted(seglen):
    s, e = off, off + seglen[n]; off = e
    binof[n] = [(b, min(e, (b + 1) * size) - max(s, b * size)) for b in range(int(s / size), min(int(e / size), nbins - 1) + 1)]
    for b, o in binof[n]: binbp[b] += o
log(f'{len(seglen)} segments, {total} bp, {len(paths)} paths, {nbins} bins of {size:.1f} bp')
print('path\tbin\tstart_bp\tend_bp\tdepth')
for name, steps in paths:
    d = collections.Counter()
    for n in steps:
        for b, o in binof[n]: d[b] += o
    for b in range(nbins):
        print(f'{name}\t{b}\t{round(b * size)}\t{round((b + 1) * size)}\t{d[b] / binbp[b] if binbp[b] else 0:.4f}')
log('done')
