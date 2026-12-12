#!/usr/bin/env python3
"""How a published gene list maps onto our gene regions.
Usage: list_coverage.py GENES.S288C.tsv ALL.refined.bed LIST.txt NAME
LIST.txt: one identifier per line (SGD systematic or standard name). Reports: identifiers, matched to an SGD nuclear
gene, placed on S288C#0, inside an all-gene region (whole gene inside), overlapping one, and the number of distinct
all-gene regions that hold at least one listed gene; plus the regions a 10 kb window per listed gene would give
(windows merged when they overlap, as regions.py builds the complex set)."""
import sys, collections
g_p, bed_p, lst_p, name = sys.argv[1:5]
rows = [l.rstrip('\n').split('\t') for l in open(g_p)]; h = rows[0]; G = [dict(zip(h, r)) for r in rows[1:]]
by = {}
for g in G: by[g['systematic'].upper()] = g; by.setdefault(g['gene'].upper(), g)
reg = [(f'S288C#0#{c}', int(s), int(e)) for c, s, e, *_ in (l.split('\t') for l in open(bed_p))]
ids = [l.strip() for l in open(lst_p) if l.strip()]
m = [by.get(i.upper()) for i in ids]; matched = [x for x in m if x]; placed = [x for x in matched if x['method'] != 'none']
inside = [x for x in placed if any(c == x['contig'] and s <= int(x['start']) and int(x['end']) <= e for c, s, e in reg)]
over = [x for x in placed if any(c == x['contig'] and s < int(x['end']) and int(x['start']) < e for c, s, e in reg)]
nreg = {(c, s, e) for x in placed for c, s, e in reg if c == x['contig'] and s < int(x['end']) and int(x['start']) < e}
W = 10000; win = collections.defaultdict(list)
for x in placed:
    s, e = int(x['start']), int(x['end']); L = max(W, e - s); mid = (s + e) // 2; a = max(0, mid - L // 2); win[x['contig']].append([a, a + L])
merged = 0
for c, v in win.items():
    v.sort(); cur = None
    for a, b in v:
        if cur and a < cur[1]: cur[1] = max(cur[1], b)
        else: merged += 1; cur = [a, b]
print(f'{name}\tids {len(ids)}\tmatched_SGD {len(matched)}\tunmatched {len(ids) - len(matched)}\tplaced_S288C {len(placed)}\tinside_all_region {len(inside)}\toverlap_all_region {len(over)}\tall_regions_hit {len(nreg)}\twindows_10kb_merged {merged}')
