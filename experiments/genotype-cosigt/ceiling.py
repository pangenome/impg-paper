#!/usr/bin/env python3
"""Per-window ceiling of the genotype score for held-out true haplotypes.
Usage: ceiling.py IDENTITY.tsv WINDOWS.tsv SAMPLE TRUE1,TRUE2 [TILE_IDENTITY.tsv]
IDENTITY.tsv: genotype_score.py identity table (window, true haplotype, identity to each panel haplotype, best).
WINDOWS.tsv: genotype_score.py windows table (sample, partition, window, window_bp, status, ...), for the scored windows.
Per scored window and true haplotype t: best identity, gap to the second-best panel haplotype, number of panel haplotypes
within 0.001 of best (any of them is scored correct). With TILE_IDENTITY.tsv (the same table for 10 kb tiles of the
windows): whether one panel haplotype is within 0.001 of the best in the whole window AND in every tile; when none is,
the true haplotype is a mosaic of panel haplotypes inside the window, and a call that follows it is scored wrong."""
import collections, statistics, sys
TOL = 0.001
ident_f, win_f, sample, truths = sys.argv[1:5]; truths = truths.split(',')
def load(f):
    d, panel = {}, None
    for l in open(f):
        x = l.rstrip('\n').split('\t')
        if x[0] == 'window': panel = x[2:-1]; continue
        d[(x[0], x[1])] = dict(zip(panel, map(float, x[2:-1])))
    return d
ident = load(ident_f)
wins = [(x[2], int(x[3])) for x in (l.rstrip('\n').split('\t') for l in open(win_f)) if x[0] == sample and x[4] != 'true_haplotype_absent']
tiles = load(sys.argv[5]) if len(sys.argv) > 5 else None
def span(w):
    c, r = w.rsplit(':', 1); s, e = map(int, r.split('-')); return c, s, e
print(f'{sample}: {len(wins)} scored windows, {sum(b for _, b in wins)} bp')
for t in truths:
    best, gap, nok, bp_unique, consistent_bp, tiled_bp = [], [], [], 0, 0, 0
    for w, bp in wins:
        d = ident[(w, t)]; v = sorted(d.values(), reverse=True)
        best.append(v[0]); gap.append(v[0] - v[1]); n = sum(x >= v[0] - TOL for x in v); nok.append(n)
        if n == 1: bp_unique += bp
        if tiles is not None:
            c, s, e = span(w)
            ts = [k for k in tiles if k[1] == t and span(k[0])[0] == c and s <= span(k[0])[1] and span(k[0])[2] <= e]
            if not ts: continue
            tiled_bp += bp
            ok = {h for h, x in d.items() if x >= v[0] - TOL}
            for k in ts:
                tb = max(tiles[k].values()); ok &= {h for h, x in tiles[k].items() if x >= tb - TOL}
            if ok: consistent_bp += bp
    q = lambda a: ' '.join(f'{p}%={statistics.quantiles(a, n=100)[p - 1]:.5f}' for p in (5, 25, 50, 75, 95))
    tot = sum(b for _, b in wins)
    print(f'{t}: best identity {q(best)}; gap best-second {q(gap)}; windows with 1/2/3+ panel haplotypes within {TOL}: '
          f'{sum(n == 1 for n in nok)}/{sum(n == 2 for n in nok)}/{sum(n >= 3 for n in nok)}; bp with a single acceptable haplotype {bp_unique}/{tot} = {bp_unique / tot:.4f}')
    if tiles is not None:
        print(f'{t}: bp of tiled windows where one haplotype is acceptable in the window and in every 10 kb tile {consistent_bp}/{tiled_bp} = {consistent_bp / tiled_bp:.4f}')
