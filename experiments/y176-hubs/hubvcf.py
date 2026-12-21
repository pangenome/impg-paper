#!/usr/bin/env python3
"""Which VCF records touch a hub? Hub = 1-bp node that the reference path visits >= T times; its positions are the
1-based reference coordinates of those visits. A record touches a hub if its REF span [POS, POS+len(REF)-1] holds one.
Usage: hubvcf.py <gfa> <vcf> <ref path> <T> <label>; one TSV row to stdout (--header for the header), log to stderr.
Columns: label, hubs, hub visits, records, records touching a hub, their REF bp, LV=0 records, LV=0 touching a hub,
their REF bp, hub visits inside an LV=0 record, hub visits inside no record."""
import sys, time, bisect, collections
H = "label hubs hub_visits records records_hub records_hub_refbp lv0 lv0_hub lv0_hub_refbp visits_in_lv0 visits_in_none".split()
if sys.argv[1] == '--header': print('\t'.join(H)); sys.exit()
gfa, vcf, ref, T, label = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5]
log = lambda m: print(f"[{time.strftime('%F %T %Z')}] hubvcf.py {label}: {m}", file=sys.stderr, flush=True)
seglen, steps = {}, None
for line in open(gfa):
    if line[0] == 'S': _, n, s = line.split('\t', 3)[:3]; seglen[n] = len(s.rstrip('\n'))
    elif line[0] == 'P' and line.split('\t', 2)[1] == ref: steps = line.split('\t')[2].split(',')
if steps is None: sys.exit(f"hubvcf.py: no path {ref} in {gfa}")
pos, off = collections.defaultdict(list), 1
for s in steps: pos[s[:-1]].append(off); off += seglen[s[:-1]]
hubs = {n: p for n, p in pos.items() if len(p) >= T and seglen[n] == 1}
hp = sorted(p for v in hubs.values() for p in v)
log(f"{len(steps)} reference steps, {off - 1} bp; {len(hubs)} hubs (1 bp, >= {T} visits), {len(hp)} visits")
n = nh = nhbp = z = zh = zhbp = 0
inside_any, inside_lv0 = [False] * len(hp), [False] * len(hp)
for line in open(vcf):
    if line[0] == '#': continue
    f = line.split('\t', 8); a, b = int(f[1]), int(f[1]) + len(f[3]) - 1
    lv0 = any(x == 'LV=0' for x in f[7].split(';'))
    i, j = bisect.bisect_left(hp, a), bisect.bisect_right(hp, b)
    n += 1; z += lv0
    if j > i:
        nh += 1; nhbp += b - a + 1
        if lv0: zh += 1; zhbp += b - a + 1
        for k in range(i, j):
            inside_any[k] = True
            if lv0: inside_lv0[k] = True
row = [label, len(hubs), len(hp), n, nh, nhbp, z, zh, zhbp, sum(inside_lv0), inside_any.count(False)]
log(' '.join(f"{h}={v}" for h, v in zip(H, row)))
print('\t'.join(map(str, row)))
