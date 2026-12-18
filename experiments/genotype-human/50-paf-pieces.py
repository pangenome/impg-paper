#!/usr/bin/env python3
# Case regions: forward pieces per sequence pair, |query gap - target gap| at each break, overlap of consecutive pieces, CIGAR indel sizes inside records. Usage: 50-paf-pieces.py PAF...
# forward records per (query, target) pair, sorted by query start; gaps between consecutive pieces and implied indel |dq - dt|
import sys, collections
for p in sys.argv[1:]:
    pr = collections.defaultdict(list)
    for l in open(p):
        f = l.split('\t')
        if f[4] == '+': pr[f[0], f[5]].append((int(f[2]), int(f[3]), int(f[7]), int(f[8])))
    npc = collections.Counter(); bins = collections.Counter(); ov = 0; ex = []
    B = [(0, 40), (40, 64), (64, 128), (128, 1000), (1000, 10**12)]
    for k, v in pr.items():
        v.sort(); npc[min(len(v), 5)] += 1
        for a, b in zip(v, v[1:]):
            dq, dt = b[0] - a[1], b[2] - a[3]
            if dt < -1000 or dq < -1000: ov += 1; continue   # not the same diagonal order (repeat hit)
            ind = abs(dq - dt); bins[next(i for i, (x, y) in enumerate(B) if x <= ind < y)] += 1; ex.append((ind, dq, dt))
    tot = sum(bins.values())
    print(p.split('/')[1], 'pairs', len(pr), 'forward pieces per pair (5=5+):', dict(sorted(npc.items())), '| consecutive breaks', tot, 'indel bins 0-40/40-64/64-128/128-1k/>1k:', [bins[i] for i in range(5)], '| out-of-order', ov, '| median gap q,t', sorted(ex)[len(ex)//2][1:] if ex else None)
    ovl = []
    for v in pr.values():
        for a, b in zip(v, v[1:]): ovl.append(max(a[1] - b[0], a[3] - b[2]))
    if ovl: print('  overlap of consecutive pieces (bp, max of query/target): median', sorted(ovl)[len(ovl) // 2], 'min', min(ovl), 'max', max(ovl))
    import re
    c = collections.Counter()
    for l in open(p):
        cg = next((x[5:] for x in l.rstrip('\n').split('\t') if x.startswith('cg:Z:')), '')
        for k, op in re.findall(r'(\d+)([MIDX=])', cg):
            if op in 'ID': k = int(k); c[next(i for i, (x, y) in enumerate(B) if x <= k < y)] += 1
    print('  CIGAR indels inside records 1-39/40-63/64-127/128-999/1000+:', [c[i] for i in range(5)])
