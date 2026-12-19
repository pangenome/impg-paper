#!/usr/bin/env python3
"""Follow one inversion through GFA files (the graph steps of impg graph). For each GFA: all path steps and reverse steps, then for
path A over [A0, A1) and path B over [B0, B1) (0-based): A bp, A bp on reverse steps, bp of nodes stepped by both A and B inside
their intervals (shared), shared bp that A and B step in opposite orientation (inverted), and A bp on nodes that B never steps on
anywhere (A-only bp, the size of the A allele bubble). Usage: invtrace.py A A0 A1 B B0 B1 NAME=GFA ... > trace.tsv"""
import sys, collections
a, a0, a1, b, b0, b1 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], int(sys.argv[5]), int(sys.argv[6])
print('step\tpaths\tsteps\treverse_steps\ta_bp\ta_reverse_bp\tshared_bp\tinverted_bp\ta_only_bp\ta_nodes')
for arg in sys.argv[7:]:
    name, gfa = arg.split('=', 1)
    L, P = {}, {}
    for l in open(gfa):
        if l[0] == 'S': f = l.split('\t', 3); L[f[1]] = len(f[2].rstrip('\n'))
        elif l[0] == 'P': f = l.split('\t'); P[f[1]] = f[2].split(',')
    if a not in P or b not in P: sys.exit(f'invtrace: path {a} or {b} not in {gfa}')
    steps = sum(len(s) for s in P.values()); rev = sum(x.endswith('-') for s in P.values() for x in s)
    def inside(p, s, e):  # node -> orientations stepped with the node fully inside [s, e)
        d, pos = collections.defaultdict(set), 0
        for x in P[p]:
            n = x[:-1]
            if pos >= s and pos + L[n] <= e: d[n].add(x[-1])
            pos += L[n]
        return d
    na, nb = inside(a, a0, a1), inside(b, b0, b1); ball = {x[:-1] for x in P[b]}
    abp = sum(L[n] for n in na)  # distinct nodes, a node stepped twice counted once
    arev = sum(L[n] for n, o in na.items() if o == {'-'})
    sh = inv = 0
    for n in na.keys() & nb.keys():
        sh += L[n]; inv += L[n] if len(na[n]) == len(nb[n]) == 1 and na[n] != nb[n] else 0
    aonly = sum(L[n] for n in na if n not in ball)
    print(f'{name}\t{len(P)}\t{steps}\t{rev}\t{abp}\t{arev}\t{sh}\t{inv}\t{aonly}\t{len(na)}')
    print(f'invtrace {name}: {gfa}, {steps} steps, {rev} reverse, {a} {a0}-{a1}: {abp} bp ({arev} reverse), shared with {b} {b0}-{b1} '
          f'{sh} bp ({inv} inverted), {aonly} bp on nodes {b} never steps', file=sys.stderr)
