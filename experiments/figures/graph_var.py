#!/usr/bin/env python3
"""Graph variability from node sharing. Usage: graph_var.py windows|haplotypes LABEL GRAPH.gfa REF_PATH WINDOW CONTIG_REGEX > OUT.tsv
The sharing of a node is the number of haplotypes of the graph (PanSN SAMPLE#HAP) that traverse it: 'core' when all do,
'private' when one does, 'shared' otherwise. Prints 'windows': per WINDOW bp of REF_PATH, its bp on nodes
shared by 1, 2, ... N haplotypes (columns h1..hN); or 'haplotypes': per haplotype, bp of its paths whose name matches CONTIG_REGEX in core, shared and
private nodes (node sharing is always counted over all paths of the graph)."""
import collections, re, sys, time
mode, label, gfa, refpath, win, rx = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5]), re.compile(sys.argv[6])
if mode not in ('windows', 'haplotypes'): sys.exit(f'unknown table {mode}')
log = lambda m: print(f"[{time.strftime('%F %T %Z')}] graph_var {label}: {m}", file=sys.stderr, flush=True)
hap = lambda s: '#'.join(s.split('#')[:2])
log(f'graph {gfa}, reference path {refpath}, window {win}, contigs {rx.pattern}')
seglen, mask, haps = {}, collections.defaultdict(int), {}
for line in open(gfa):
    if line[0] == 'S':
        f = line.rstrip('\n').split('\t', 3); seglen[f[1]] = len(f[2])
    elif line[0] == 'P':
        f = line.rstrip('\n').split('\t', 3); bit = 1 << haps.setdefault(hap(f[1]), len(haps))
        for st in f[2].split(','): mask[st[:-1]] |= bit
nh = len(haps)
log(f'{len(seglen)} segments, {nh} haplotypes {sorted(haps)}')
share = lambda n: bin(mask[n]).count('1')
cls = lambda n: 'core' if bin(mask[n]).count('1') == nh else ('private' if bin(mask[n]).count('1') == 1 else 'shared')
W, H, found = collections.defaultdict(collections.Counter), collections.defaultdict(collections.Counter), False
for line in open(gfa):
    if line[0] != 'P': continue
    f = line.rstrip('\n').split('\t', 3)
    isref, keep = f[1] == refpath, bool(rx.search(f[1]))
    if not (isref or keep): continue
    pos = 0
    for st in f[2].split(','):
        n = st[:-1]; L = seglen[n]; c = cls(n)
        if keep: H[hap(f[1])][c] += L
        if isref:
            s = pos
            while s < pos + L:
                e = min(pos + L, (s // win + 1) * win); W[s // win][share(n)] += e - s; s = e
        pos += L
    found |= isref
if not found: sys.exit(f'{gfa}: no path {refpath}')
o = sys.stdout
if mode == 'windows':
    o.write('graph\thaplotypes\tstart\tend\t' + '\t'.join(f'h{k}' for k in range(1, nh + 1)) + '\n')
    for w in sorted(W): o.write(f"{label}\t{nh}\t{w * win}\t{w * win + sum(W[w].values())}\t" + '\t'.join(str(W[w][k]) for k in range(1, nh + 1)) + '\n')
else:
    o.write('graph\thaplotype\tpath_bp\tcore_bp\tshared_bp\tprivate_bp\n')
    for h in sorted(H): o.write(f"{label}\t{h}\t{sum(H[h].values())}\t{H[h]['core']}\t{H[h]['shared']}\t{H[h]['private']}\n")
log(f"{len(W)} windows on {refpath}, {sum(sum(c.values()) for c in W.values())} bp; " +
    '; '.join(f"{h} {H[h]['private']}/{sum(H[h].values())} private" for h in sorted(H)))
