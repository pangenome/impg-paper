#!/usr/bin/env python3
"""vg snarls (vg view -R JSON) whose two boundary nodes the reference steps and whose reference span contains [START, END]: the
smallest five, with the boundary nodes, their reference positions, top level or not, and snarl type.
Usage: snarlspan.py GFA SNARLS.json REFPATH START END"""
import sys, json
gfa, sn, ref, s0, e0 = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
L, rp = {}, {}
for l in open(gfa):
    if l[0] == 'S': a = l.split('\t', 3); L[a[1]] = len(a[2].rstrip('\n'))
    elif l[0] == 'P' and l.split('\t', 2)[1] == ref:
        o = 0
        for s in l.split('\t')[2].split(','): rp.setdefault(s[:-1], []).append(o + 1); o += L[s[:-1]]
rows = []
for l in open(sn):
    j = json.loads(l); a, b = j['start']['node_id'], j['end']['node_id']
    if a in rp and b in rp:
        pa, pb = min(rp[a]), min(rp[b]); lo, hi = min(pa, pb), max(pa + L[a] - 1, pb + L[b] - 1)
        if lo <= s0 and hi >= e0: rows.append((hi - lo, lo, hi, a, b, len(rp[a]), len(rp[b]), 'parent' not in j, j.get('type', 'unclassified'), j.get('directed_acyclic_net_graph', False)))
print('span\tstart\tend\tnode_a\tnode_b\tref_steps_a\tref_steps_b\ttop_level\ttype\tacyclic')
for r in sorted(rows)[:5]: print(*r, sep='\t')
