#!/usr/bin/env python3
# Case regions: bp of nodes where GRCh38 and the median haplotype differ in traversals, and loop nodes (traversed > 1 time by a path). Usage: 51-graph-loops.py GFA
# bp of nodes where grch38 differs from the median haplotype, split by: node traversed >1 time by some path (loop) or not
import sys, collections, statistics
seg, paths = {}, {}
for l in open(sys.argv[1]):
    f = l.rstrip('\n').split('\t')
    if f[0] == 'S': seg[f[1]] = len(f[2])
    elif f[0] == 'P': paths[f[1]] = collections.Counter(s[:-1] for s in f[2].split(','))
g = next(p for p in paths if p.startswith('grch38')); haps = [p for p in paths if p != g]
med = {n: statistics.median(paths[h][n] for h in haps) for n in seg}
loop = {n for n in seg if max(c[n] for c in paths.values()) > 1}
d = [n for n in seg if paths[g][n] != med[n]]
print(sys.argv[1].split('/')[0], 'distinguishing bp', sum(seg[n] for n in d), 'in loop nodes', sum(seg[n] for n in d if n in loop), '| grch38 has more copies:', sum(seg[n] for n in d if paths[g][n] > med[n]), 'bp, fewer:', sum(seg[n] for n in d if paths[g][n] < med[n]), 'bp | loop nodes', len(loop), sum(seg[n] for n in loop), 'bp')
