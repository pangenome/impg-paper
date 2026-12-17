#!/usr/bin/env python3
"""N bases in the path stretch of each candidate site, for candidates spanning more than MIN bp of reference.
Usage: ngaps.py graph.gfa cands.tsv MIN > out.tsv (columns of cands.tsv plus path_internal_N_bp)"""
import sys
gfa, cf, mn = sys.argv[1], sys.argv[2], int(sys.argv[3])
rows = [l.rstrip('\n').split('\t') for l in open(cf)]
head, long_ = rows[0], [r for r in rows[1:] if int(r[4]) - int(r[3]) > mn]
paths = {r[0] for r in long_}
nseg, steps = {}, {}
for l in open(gfa):
    if l[0] == 'S':
        _, n, s = l.split('\t', 3)[:3]; c = s.count('N')
        if c: nseg[n] = c
    elif l[0] == 'P':
        a = l.split('\t')
        if a[1] in paths: steps[a[1]] = [s[:-1] for s in a[2].split(',')]
print('\t'.join(head + ['path_internal_N_bp']))
for r in long_:
    ps, pe = int(r[5]), int(r[6])
    print('\t'.join(r + [str(sum(nseg.get(x, 0) for x in steps[r[0]][ps + 1:pe]))]))
print(f"[ngaps] {len(long_)} candidates over {mn} bp, {len(nseg)} segments with N", file=sys.stderr)
