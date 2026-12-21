#!/usr/bin/env python3
"""Y3 on unique bp: as paper-placeholders/y3-recall.py, but the projected intervals are merged per target sequence over all tiles,
so a target base reached from two tiles counts once (S288C#0 excluded). Usage: y3-recall-unique.py W > y3.recall.unique.tsv"""
import collections, sys, time
def log(m): print(f"[{time.strftime('%F %T %Z')}] y3-recall-unique: {m}", file=sys.stderr, flush=True)
W = sys.argv[1]
def merged(path):
    d = collections.defaultdict(list)
    for l in open(path):
        f = l.split('\t')
        if not f[0].startswith('S288C#0#'): d[f[0]].append((int(f[1]), int(f[2])))
    out = {}
    for k, iv in d.items():
        iv.sort(); m = [list(iv[0])]
        for s, e in iv[1:]:
            if s <= m[-1][1]: m[-1][1] = max(m[-1][1], e)
            else: m.append([s, e])
        out[k] = m
    log(f'{path}: {len(out)} target sequences, {size(out)} unique bp')
    return out
def size(a): return sum(e - s for v in a.values() for s, e in v)
def inter(a, b):
    t = 0
    for k, v in a.items():
        w, j = b.get(k, []), 0
        for s, e in v:
            while j < len(w) and w[j][1] <= s: j += 1
            i = j
            while i < len(w) and w[i][0] < e: t += min(e, w[i][1]) - max(s, w[i][0]); i += 1
    return t
print('set\tmax_depth\tunique_bp\tbaseline_unique_bp\tshared_bp\trecall\textra_bp')
for m in (1, 2, 3):
    base = merged(f'{W}/none/tiles.x.m{m}.bed'); bs = size(base)
    for s in ('none', 'giant_0.99', 'tree_5_2_0.05'):
        x = base if s == 'none' else merged(f'{W}/{s}/tiles.x.m{m}.bed'); sh, ls = inter(x, base), size(x)
        print(f'{s}\t{m}\t{ls}\t{bs}\t{sh}\t{sh / bs:.4f}\t{ls - sh}')
