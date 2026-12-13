#!/usr/bin/env python3
"""Subgraph of a GFA induced by a list of paths: their P lines, the nodes they visit, the links they traverse.
Usage: subgfa.py IN.gfa PATHS.txt OUT.gfa"""
import sys, time
gi, pl, go = sys.argv[1:4]
keep = set(open(pl).read().split())
def log(m): print(f"[{time.strftime('%F %T %Z')}] {m}", file=sys.stderr, flush=True)
flip = {'+': '-', '-': '+'}
P, nodes, links = [], set(), set()
for line in open(gi):
    if line[0] == 'P':
        a = line.split('\t')
        if a[1] not in keep: continue
        P.append(line); st = [(s[:-1], s[-1]) for s in a[2].split(',')]
        nodes.update(n for n, _ in st)
        for (x, xo), (y, yo) in zip(st, st[1:]): links.add((x, xo, y, yo)); links.add((y, flip[yo], x, flip[xo]))
missing = keep - {l.split('\t')[1] for l in P}
if missing: sys.exit(f"paths not in {gi}: {sorted(missing)}")
ns = nl = 0
with open(go, 'w') as o:
    for line in open(gi):
        t = line[0]
        if t == 'H': o.write(line)
        elif t == 'S' and line.split('\t', 2)[1] in nodes: o.write(line); ns += 1
        elif t == 'L':
            a = line.split('\t')
            if (a[1], a[2], a[3], a[4]) in links: o.write(line); nl += 1
    o.writelines(P)
log(f"{go}: {len(P)} paths, {ns} nodes, {nl} links (from {gi})")
