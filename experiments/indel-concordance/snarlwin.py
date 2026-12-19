#!/usr/bin/env python3
"""vg snarls (vg view -R JSON) of a graph: counts by (top level, type, directed acyclic, start-end reachable), then every snarl with a
boundary node at a reference position inside [START, END] that is not a plain ultrabubble: cyclic, unclassified, boundaries more
than 5 kb apart on the reference, or a boundary the reference does not step. Usage: snarlwin.py GFA SNARLS.json REFPATH START END"""
import sys, json, collections
gfa, sn, ref, s0, e0 = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
L, rp = {}, {}
for l in open(gfa):
    if l[0] == 'S': a = l.split('\t', 3); L[a[1]] = len(a[2].rstrip('\n'))
    elif l[0] == 'P' and l.split('\t', 2)[1] == ref:
        o = 0
        for s in l.split('\t')[2].split(','): rp.setdefault(s[:-1], []).append(o); o += L[s[:-1]]
c = collections.Counter(); rows = []
for l in open(sn):
    j = json.loads(l); top = 'parent' not in j; a, b = j['start']['node_id'], j['end']['node_id']
    pa, pb = rp.get(a, [None])[0], rp.get(b, [None])[0]; dag = j.get('directed_acyclic_net_graph', False)
    c[(top, j.get('type', 'unclassified'), dag, j.get('start_end_reachable', False))] += 1
    if any(p is not None and s0 <= p <= e0 for p in (pa, pb)) and (not dag or j.get('type') != 1 or None in (pa, pb) or abs(pb - pa) > 5000):
        rows.append(f"top={top} type={j.get('type', 'unclassified')} acyclic={dag} start={a}@{pa} end={b}@{pb}")
for k, v in sorted(c.items(), key=str): print('count', *k, v, sep='\t')
print(*rows, sep='\n')
