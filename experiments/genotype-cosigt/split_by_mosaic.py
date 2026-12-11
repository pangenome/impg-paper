#!/usr/bin/env python3
"""Split a genotype score by whether the true haplotypes are single panel haplotypes at 10 kb scale inside each window.
Usage: split_by_mosaic.py WINDOW_IDENTITY.tsv TILE_IDENTITY.tsv TRUE1,TRUE2 WINDOWS.tsv SAMPLE...
A window is 'single' when, for both true haplotypes, one panel haplotype is within 0.001 of the best in the whole window
and in every 10 kb tile; otherwise 'mosaic'. Prints both_correct bp fraction per sample and class."""
import collections, sys
TOL = 0.001
wi, ti, truths, wf = sys.argv[1:5]; truths = truths.split(','); samples = sys.argv[5:]
def load(f):
    d, panel = {}, None
    for l in open(f):
        x = l.rstrip('\n').split('\t')
        if x[0] == 'window': panel = x[2:-1]; continue
        d[(x[0], x[1])] = dict(zip(panel, map(float, x[2:-1])))
    return d
W, T = load(wi), load(ti)
def span(w): c, r = w.rsplit(':', 1); s, e = map(int, r.split('-')); return c, s, e
tiles = collections.defaultdict(list)
for (k, t) in T: tiles[span(k)[0]].append((span(k), t))
def cls(w):
    c, s, e = span(w)
    for t in truths:
        if (w, t) not in W: return None
        b = max(W[(w, t)].values()); ok = {h for h, x in W[(w, t)].items() if x >= b - TOL}
        ts = [k for k, tt in tiles[c] if tt == t and s <= k[1] and k[2] <= e]
        if not ts: return None
        for k in ts:
            d = T[(f'{k[0]}:{k[1]}-{k[2]}', t)]; tb = max(d.values()); ok &= {h for h, x in d.items() if x >= tb - TOL}
        if not ok: return 'mosaic'
    return 'single'
acc = collections.defaultdict(lambda: [0, 0])
for l in open(wf):
    x = l.rstrip('\n').split('\t')
    if x[0] not in samples or x[4] == 'true_haplotype_absent': continue
    k = cls(x[2])
    if k is None: continue
    acc[(x[0], k)][1] += int(x[3]); acc[(x[0], k)][0] += int(x[3]) if x[4] == 'both_correct' else 0
for s in samples:
    print(s, ' '.join(f'{k}: {acc[(s, k)][0]}/{acc[(s, k)][1]} = {acc[(s, k)][0] / acc[(s, k)][1]:.4f}' for k in ('single', 'mosaic') if acc[(s, k)][1]))
