#!/usr/bin/env python3
"""Is each SyRI call (invtruth.py collect) an inversion in the graph? For a call between sequences A and B: nodes that path A steps
on inside its interval and path B steps on inside its interval are shared; shared bp with opposite step orientation are inverted bp.
The call is 'inverted' if more than half of the shared bp are inverted, 'forward' if some bp are shared and at most half inverted,
'unshared' if the two intervals share no node (at 80% identity few nodes are shared at all, so the state uses shared bp only).
For calls with S288C on one side, the largest LV=0 VCF record overlapping the S288C interval is given (POS+REF length).
Usage: invgraph.py GRAPH.gfa GRAPH.vcf truth.tsv NAME > calls.tsv  (stderr: counts per type and state)"""
import sys, collections
gfa, vcf, truth, name = sys.argv[1:5]
L, P = {}, {}
for l in open(gfa):
    if l[0] == 'S': a = l.split('\t', 3); L[a[1]] = len(a[2].rstrip('\n'))
    elif l[0] == 'P':
        a = l.split('\t'); pos, steps = 0, []
        for s in a[2].split(','):
            n = s[:-1]; steps.append((pos, pos + L[n], n, s[-1])); pos += L[n]
        P[a[1]] = steps
def nodes(p, s, e):  # node -> set of orientations stepped inside [s, e) (node fully inside)
    d = collections.defaultdict(set)
    for a, b, n, o in P[p]:
        if a >= s and b <= e: d[n].add(o)
    return d
lv0 = []
for l in open(vcf):
    if l[0] == '#': continue
    a = l.split('\t', 8)
    if ';LV=0' in a[7] or a[7].startswith('LV=0'): lv0.append((int(a[1]), int(a[1]) + len(a[3]) - 1))
c = collections.Counter()
print('graph\tid\ttype\tseq_a\tstart_a\tend_a\tseq_b\tstart_b\tend_b\tshared_bp\tinverted_bp\tstate\tlv0_s288c')
for i, l in enumerate(open(truth)):
    if i == 0: continue
    t = l.rstrip('\n').split('\t'); sa, a0, a1, sb, b0, b1 = t[2], int(t[3]), int(t[4]), t[5], int(t[6]), int(t[7])
    if sa not in P or sb not in P: sys.exit(f'invgraph: path {sa} or {sb} not in {gfa}')
    na, nb = nodes(sa, a0, a1), nodes(sb, b0, b1); sh = inv = 0
    for n in na.keys() & nb.keys():
        sh += L[n]; inv += L[n] if len(na[n]) == len(nb[n]) == 1 and na[n] != nb[n] else 0
    st = 'inverted' if inv > sh / 2 else 'forward' if sh else 'unshared'
    v = ''
    if 'S288C#0#chrV' in (sa, sb):
        s, e = (a0 + 1, a1) if sa == 'S288C#0#chrV' else (b0 + 1, b1)
        o = [(y - x + 1, x) for x, y in lv0 if x <= e and y >= s]
        v = f'{max(o)[1]}+{max(o)[0]}' if o else 'none'
    c[(t[1], st)] += 1
    print(f'{name}\t{t[0]}\t{t[1]}\t{sa}\t{a0}\t{a1}\t{sb}\t{b0}\t{b1}\t{sh}\t{inv}\t{st}\t{v}')
print(f'invgraph {name}: ' + ', '.join(f'{k[0]} {k[1]} {v}' for k, v in sorted(c.items())), file=sys.stderr)
