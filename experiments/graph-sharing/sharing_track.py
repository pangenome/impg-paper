#!/usr/bin/env python3
"""Which haplotypes share each base of a reference path. Usage: sharing_track.py GRAPH.gfa REF_PATH > OUT.tsv
For every node of REF_PATH, the haplotypes (PanSN SAMPLE#HAP, over all paths) that traverse it; consecutive nodes with
the same haplotype set are merged. Columns: start, end (on REF_PATH, 0-based), n (haplotypes), haplotypes (','-joined)."""
import sys, time
gfa, ref = sys.argv[1:3]
log = lambda m: print(f"[{time.strftime('%F %T %Z')}] sharing_track: {m}", file=sys.stderr, flush=True)
hap = lambda s: '#'.join(s.split('#')[:2])
seglen, sets, refsteps = {}, {}, None
for line in open(gfa):
    if line[0] == 'S':
        f = line.rstrip('\n').split('\t', 3); seglen[f[1]] = len(f[2])
    elif line[0] == 'P':
        f = line.rstrip('\n').split('\t', 3); h = hap(f[1])
        steps = [st[:-1] for st in f[2].split(',')]
        for n in steps: sets.setdefault(n, set()).add(h)
        if f[1] == ref: refsteps = steps
if refsteps is None: sys.exit(f'sharing_track: {gfa} has no path {ref}')
allh = sorted({h for s in sets.values() for h in s})
log(f'{gfa}: {len(seglen)} segments, {len(allh)} haplotypes, {ref} {len(refsteps)} steps')
print('start\tend\tn\thaplotypes')
pos, cur, cs = 0, None, 0
for n in refsteps:
    k = ','.join(sorted(sets[n]))
    if k != cur:
        if cur is not None: print(f'{cs}\t{pos}\t{cur.count(",") + 1}\t{cur}')
        cur, cs = k, pos
    pos += seglen[n]
print(f'{cs}\t{pos}\t{cur.count(",") + 1}\t{cur}')
log(f'{ref}: {pos} bp')
