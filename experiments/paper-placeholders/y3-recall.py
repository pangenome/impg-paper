#!/usr/bin/env python3
"""Y3: bp recall of sparse wfmash sets against wfmash all pairs, per transitive depth, as yeast235/region_summary.py
(union of the projected intervals per (tile, target haplotype), the S288C#0 haplotype excluded).
Usage: y3-recall.py W > y3.recall.tsv   (W holds none/, giant_0.99/, tree_5_2_0.05/ with tiles.x.m{1,2,3}.bed)"""
import collections, sys, time
def log(m): print(f"[{time.strftime('%F %T %Z')}] y3-recall: {m}", file=sys.stderr, flush=True)
W, ref = sys.argv[1], 'S288C#0'
hap = lambda s: '#'.join(s.split('#')[:2])
def tile_sets(path):
    d, n = collections.defaultdict(list), 0
    for l in open(path):
        f = l.rstrip('\n').split('\t'); n += 1
        if hap(f[0]) != ref: d[(f[3], f[0])].append((int(f[1]), int(f[2])))
    out = {}
    for k, iv in d.items():
        iv.sort(); m = [list(iv[0])]
        for s, e in iv[1:]:
            if s <= m[-1][1]: m[-1][1] = max(m[-1][1], e)
            else: m.append([s, e])
        out[k] = m
    log(f'{path}: {n} rows, {len(out)} (tile, target) keys')
    return out
size = lambda a: sum(e - s for iv in a.values() for s, e in iv)
def inter(a, b):
    t = 0
    for k, iv in a.items():
        for s, e in iv:
            for s2, e2 in b.get(k, []): t += max(0, min(e, e2) - max(s, s2))
    return t
print('set\tmax_depth\tbaseline\tbp\tbaseline_bp\tshared_bp\trecall\textra_bp')
for m in (1, 2, 3):
    base = tile_sets(f'{W}/none/tiles.x.m{m}.bed'); bs = size(base)
    for s in ('none', 'giant_0.99', 'tree_5_2_0.05'):
        x = base if s == 'none' else tile_sets(f'{W}/{s}/tiles.x.m{m}.bed')
        sh, ls = inter(x, base), size(x)
        print(f'{s}\t{m}\tnone.m{m}\t{ls}\t{bs}\t{sh}\t{sh / bs:.4f}\t{ls - sh}')
