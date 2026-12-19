#!/usr/bin/env python3
"""Compare two GFAs of one input: nodes, bp, links, node ids whose sequence changed, paths whose spelling differs. Usage: compare.py NAME BASE.gfa FIX.gfa"""
import sys, hashlib
comp = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
def load(fn):
    seg, links, paths = {}, set(), {}
    for l in open(fn):
        c = l.rstrip('\n').split('\t')
        if c[0] == 'S': seg[c[1]] = c[2]
        elif c[0] == 'L': links.add(tuple(c[1:5]))
        elif c[0] == 'P': paths[c[1]] = c[2].split(',')
    spell = {p: hashlib.md5(''.join(seg[s[:-1]] if s[-1] == '+' else seg[s[:-1]].translate(comp)[::-1] for s in st).encode()).hexdigest() for p, st in paths.items()}
    return seg, links, paths, spell
n, (bs, bl, bp, bsp), (fs, fl, fp, fsp) = sys.argv[1], load(sys.argv[2]), load(sys.argv[3])
moved = sum(1 for k in bs if fs.get(k) != bs[k])
steps_diff = sum(1 for p in bp if bp[p] != fp.get(p))
print('\t'.join(map(str, [n, len(bs), len(fs), sum(map(len, bs.values())), sum(map(len, fs.values())), len(bl), len(fl), moved, steps_diff, sum(bsp[p] != fsp.get(p) for p in bsp), len(bp)])))
