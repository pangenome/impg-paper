#!/usr/bin/env python3
"""Nodes that join distant reference positions: every step of every path gets the reference position of the path's last step on
a node the reference visits once; a node whose steps get positions more than MIN bp apart joins those positions into one cycle.
Usage: bridges.py GFA REFPATH MIN START END   (lists bridges touching the 1-based window START-END). TSV on stdout."""
import sys, collections
gfa, refname, mn, ws, we = sys.argv[1], sys.argv[2], *map(int, sys.argv[3:6])
seg, paths = {}, {}
for l in open(gfa):
    if l[0] == 'S': a = l.split('\t', 3); seg[a[1]] = len(a[2].rstrip('\n'))
    elif l[0] == 'P': a = l.split('\t'); paths[a[1]] = [s[:-1] for s in a[2].split(',')]
pos = collections.defaultdict(list); o = 0
for n in paths[refname]: pos[n].append(o + 1); o += seg[n]
uniq = {n: p[0] for n, p in pos.items() if len(p) == 1}
at = collections.defaultdict(list)  # node -> (ref position, path)
for name, st in paths.items():
    lp = None
    for n in st:
        if n in uniq: lp = uniq[n]
        if name == refname: [at[n].append((p, name)) for p in pos[n]] if n not in uniq else None
        elif lp is not None: at[n].append((lp, name))
print('node\tbp\tsteps\tmin_pos\tmax_pos\tspan\tpaths')
rows = []
for n, v in at.items():
    ps = [p for p, _ in v]; a, b = min(ps), max(ps)
    if b - a > mn and (ws <= a <= we or ws <= b <= we):
        rows.append((n, seg[n], len(v), a, b, b - a, ','.join(sorted({x.split('#')[0] + '@' + str(p) for p, x in v if p in (a, b)}))))
for r in sorted(rows, key=lambda r: r[3]): print('\t'.join(map(str, r)))
print(f'{len(rows)} bridge nodes over {mn} bp touching {ws}-{we}', file=sys.stderr)
