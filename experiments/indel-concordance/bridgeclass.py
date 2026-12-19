#!/usr/bin/env python3
"""Classify the bridge nodes of bridges.py (a node whose steps get S288C positions more than MIN bp apart).
Per bridge node: one-sided span (bridges.py: position of the last reference-anchored step in walk order), two-sided span (each step
gets the anchors before and after it in walk order, a pair of steps counts only if all its anchors are more than MIN apart, so a
path that walks an inversion backwards is not far from a forward path at the same place), orientation of the two extreme steps
(same / opposite), and SyRI call (truth.tsv) that contains two of its steps on the two paths (INV, INVTR or INVDP, slack SLACK bp).
Usage: bridgeclass.py GFA REFPATH MIN truth.tsv SLACK NAME > nodes.tsv  (stderr: counts)"""
import sys, collections
gfa, refname, mn, truth, slack, name = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4], int(sys.argv[5]), sys.argv[6]
L, P = {}, {}
for l in open(gfa):
    if l[0] == 'S': a = l.split('\t', 3); L[a[1]] = len(a[2].rstrip('\n'))
    elif l[0] == 'P': a = l.split('\t'); P[a[1]] = [(s[:-1], s[-1]) for s in a[2].split(',')]
pos = collections.defaultdict(list); o = 0
for n, _ in P[refname]: pos[n].append(o + 1); o += L[n]
uniq = {n: p[0] for n, p in pos.items() if len(p) == 1}
st = collections.defaultdict(list)  # node -> (path, path offset, orientation, prev anchor, next anchor)
for p, steps in P.items():
    off, offs = 0, []
    for n, _ in steps: offs.append(off); off += L[n]
    nxt = [None] * len(steps); a = None
    for i in range(len(steps) - 1, -1, -1):
        if steps[i][0] in uniq: a = uniq[steps[i][0]]
        nxt[i] = a
    a = None
    for i, (n, ori) in enumerate(steps):
        if n in uniq: a = uniq[n]
        if p == refname:
            for x in ([uniq[n]] if n in uniq else pos[n]): st[n].append((p, offs[i], ori, x, x))
        elif a is not None: st[n].append((p, offs[i], ori, a, nxt[i] if nxt[i] is not None else a))
calls = collections.defaultdict(list)
for i, l in enumerate(open(truth)):
    if i == 0: continue
    t = l.rstrip('\n').split('\t'); calls[(t[2], t[5])].append((t[1], int(t[3]), int(t[4]), int(t[6]), int(t[7])))
def syri(v):
    best = 'none'
    for i in range(len(v)):
        for j in range(len(v)):
            for ty, a0, a1, b0, b1 in calls.get((v[i][0], v[j][0]), ()):
                if a0 - slack <= v[i][1] <= a1 + slack and b0 - slack <= v[j][1] <= b1 + slack:
                    if ty == 'INV': return 'INV'
                    best = 'INVTR/INVDP'
    return best
print('graph\tnode\tbp\tsteps\tmin_pos\tmax_pos\tspan\tspan2\textreme_orient\tsyri\tmin_step\tmax_step')
c = collections.Counter()
for n, v in st.items():
    lo, hi = min(v, key=lambda x: x[3]), max(v, key=lambda x: x[3])
    span = hi[3] - lo[3]
    if span <= mn: continue
    # two-sided: largest distance between the anchor pairs of two steps, measured as the closest anchors of the pair
    span2 = 0
    for s in v:
        for t in v:
            d = min(abs(x - y) for x in (s[3], s[4]) for y in (t[3], t[4]))
            if d > span2: span2 = d
    orient = 'same' if lo[2] == hi[2] else 'opposite'
    sy = syri(v) if len(v) <= 200 else 'skipped(>200 steps)'
    c[('one-sided', orient, sy)] += 1
    if span2 > mn: c[('two-sided', orient, sy)] += 1
    f = lambda s: f'{s[0]}:{s[1]}{s[2]}@{s[3]}'
    print(f'{name}\t{n}\t{L[n]}\t{len(v)}\t{lo[3]}\t{hi[3]}\t{span}\t{span2}\t{orient}\t{sy}\t{f(lo)}\t{f(hi)}')
for k in ('one-sided', 'two-sided'):
    tot = sum(v for x, v in c.items() if x[0] == k)
    print(f'bridgeclass {name} {k}: {tot} nodes; ' + ', '.join(f'{x[1]}/{x[2]} {v}' for x, v in sorted(c.items()) if x[0] == k), file=sys.stderr)
