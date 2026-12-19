#!/usr/bin/env python3
"""Can a site span reference positions LEFT to RIGHT? We remove the two boundary nodes, the reference step before the one at LEFT and
the reference step after the one at RIGHT, and search the graph (nodes and links, orientation ignored) from the reference
node at LEFT. If the search reaches a reference node outside [LEFT, RIGHT] (or a node only reached through such nodes), the two cuts
do not separate the graph and something leaks: we print the shortest leak, each node with its length, its first reference position
and the paths that step it. With several LEFT (scan mode) we print, per LEFT, only the first RIGHT that separates.
Usage: cutleak.py GFA REFPATH LEFT[,LEFT...] RIGHT[,RIGHT...] > leaks.txt"""
import sys, collections, bisect
gfa, ref, lefts, rights = sys.argv[1], sys.argv[2], [int(x) for x in sys.argv[3].split(',')], [int(x) for x in sys.argv[4].split(',')]
L, adj, P = {}, collections.defaultdict(set), {}
for l in open(gfa):
    if l[0] == 'S': a = l.split('\t', 3); L[a[1]] = len(a[2].rstrip('\n'))
    elif l[0] == 'L': a = l.split('\t'); adj[a[1]].add(a[3]); adj[a[3]].add(a[1])
    elif l[0] == 'P': a = l.split('\t'); P[a[1]] = [s[:-1] for s in a[2].split(',')]
rs, o, steps = collections.defaultdict(list), 0, []
for n in P[ref]: rs[n].append(o + 1); steps.append((o + 1, n)); o += L[n]
who = collections.defaultdict(set)
for name, st in P.items():
    for n in st: who[n].add(name.split('#')[0])
starts = [q for q, n in steps]
def step_at(p): return bisect.bisect_right(starts, p) - 1
def test(il, ir):
    """search from the reference step il with the boundaries il - 1 and ir + 1 removed; return (parents, leak node or None)"""
    cut = {steps[il - 1][1], steps[ir + 1][1]}; lo, hi = steps[il][0], steps[ir][0] + L[steps[ir][1]] - 1
    start = steps[il][1]; par = {start: None}; dq = collections.deque([start])
    while dq:
        u = dq.popleft()
        for v in adj[u]:
            if v in par or v in cut: continue
            par[v] = u
            if v in rs and any(p < lo or p > hi for p in rs[v]) and not any(lo <= p <= hi for p in rs[v]): return par, v
            dq.append(v)
    return par, None
def chain_of(par, v):
    c = []
    while v is not None: c.append(v); v = par[v]
    return c[::-1]
if len(lefts) > 1:
    for left in lefts:
        il = step_at(left); hit = next((r for r in rights if step_at(r) > il and test(il, step_at(r))[1] is None), None)
        print(f'## LEFT {left} (step at {steps[il][0]}, boundary node {steps[il - 1][1]}): first separating RIGHT {hit}')
    sys.exit(0)
left = lefts[0]; il = step_at(left)
for right in rights:
    ir = step_at(right); par, leak = test(il, ir); lo, hi = steps[il][0], steps[ir][0] + L[steps[ir][1]] - 1; start = steps[il][1]
    print(f'## LEFT {left} (step at {lo}, node {start}, boundary {steps[il - 1][1]}) RIGHT {right} (step ends at {hi}, node {steps[ir][1]}, boundary {steps[ir + 1][1]}): '
          f'{"separated, inside " + str(len(par)) + " nodes" if leak is None else "leak to node " + leak + " at ref " + ",".join(map(str, rs[leak][:5])) + " via " + str(len(chain_of(par, leak))) + " nodes"}')
    if leak is not None:
        for v in chain_of(par, leak):
            r = rs.get(v); print(f'{v}\t{L[v]} bp\tref {",".join(map(str, r[:5])) if r else "-"}\t{",".join(sorted(who[v]))}')
