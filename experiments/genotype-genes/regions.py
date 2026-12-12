#!/usr/bin/env python3
"""Gene-based genotyping regions on S288C#0, before refinement.

Usage: regions.py GENES_TSV CONTIG_FAI COMPLEX_TSV OUT_DIR

Window of a gene: its S288C#0 placement extended symmetrically to at least MIN_LEN bp (genes longer than MIN_LEN are
kept as they are); at a contig end the window is clipped there and extended on the other side, so it keeps MIN_LEN bp.
Writes, with PanSN contig names (S288C#0#chrX):
- all.literal.bed: the window of every placed gene, overlapping windows merged (the rule as asked; only measured, see
  README for why it is not genotyped);
- all.pre.bed: one window per gene, chosen left to right on each contig among Verified and Uncharacterized genes so that
  no two windows overlap (a gene is taken when its window starts at or after the end of the last window taken); name =
  gene name;
- complex.pre.bed: the window of every gene of COMPLEX_TSV (columns gene, systematic, category, reason), overlapping
  windows merged, name = the genes joined by '+';
- regions.stats.tsv: count, min, median, max and bp covered (union) of each set.
"""
import collections, statistics, sys, time

MIN_LEN = 10000

def log(m): print(f"[{time.strftime('%F %T %Z')}] regions: {m}", file=sys.stderr, flush=True)

genes_tsv, fai, complex_tsv, out = sys.argv[1:5]
clen = {l.split('\t')[0]: int(l.split('\t')[1]) for l in open(fai)}
genes = [dict(zip(h, l.rstrip('\n').split('\t'))) for h in [open(genes_tsv).readline().rstrip('\n').split('\t')] for l in list(open(genes_tsv))[1:]]
placed = [g for g in genes if g['method'] != 'none']
log(f'{len(genes)} genes, {len(placed)} placed, MIN_LEN {MIN_LEN}')

def window(g):
    c, s, e = g['contig'], int(g['start']), int(g['end'])
    if e - s >= MIN_LEN: return c, s, e
    pad = MIN_LEN - (e - s); s, e = s - pad // 2, e + pad - pad // 2
    if s < 0: e, s = min(clen[c], e - s), 0
    if e > clen[c]: s, e = max(0, s - (e - clen[c])), clen[c]
    return c, s, e

def merge(rows):
    out = []
    for c, s, e, n in sorted(rows, key=lambda x: (x[0], x[1], x[2])):
        if out and out[-1][0] == c and s < out[-1][2]:
            out[-1][2] = max(out[-1][2], e); out[-1][3].append(n)
        else: out.append([c, s, e, [n]])
    return out

def stats(name, rows):
    L = sorted(e - s for c, s, e, *_ in rows)
    cov = sum(e - s for c, s, e, _ in merge([(c, s, e, '') for c, s, e, *_ in rows]))
    r = (name, len(L), L[0], statistics.median(L), L[-1], cov, sum(1 for x in L if x < MIN_LEN))
    log(f'{name}: {r[1]} regions, length min {r[2]} median {r[3]} max {r[4]}, {r[5]} bp covered, {r[6]} under {MIN_LEN} bp')
    return r

def write(path, rows):
    with open(path, 'w') as o:
        for c, s, e, n in rows: o.write(f'{c}\t{s}\t{e}\t{n}\n')

res = []
lit = merge([(*window(g), g['gene']) for g in placed])
write(f'{out}/all.literal.bed', [(c, s, e, f'merged{i}_{len(n)}genes') for i, (c, s, e, n) in enumerate(lit)])
res.append(stats('all.literal', lit))
pick, last = [], {}
cand = sorted((window(g) + (g['gene'],) for g in placed if g['class'] in ('Verified', 'Uncharacterized')), key=lambda x: (x[0], x[1], x[2]))
for c, s, e, n in cand:
    if s >= last.get(c, -1):
        pick.append((c, s, e, n)); last[c] = e
write(f'{out}/all.pre.bed', pick)
log(f'all: {len(pick)} non-overlapping gene windows chosen among {len(cand)} Verified/Uncharacterized placed genes')
res.append(stats('all.pre', pick))
cx = [l.rstrip('\n').split('\t') for l in list(open(complex_tsv))[1:]]
byname = {g['gene']: g for g in genes}
miss = [x[0] for x in cx if x[0] not in byname or byname[x[0]]['method'] == 'none']
if miss: log(f'complex genes not placed, left out: {",".join(miss)}')
cm = merge([(*window(byname[x[0]]), x[0]) for x in cx if x[0] not in miss])
write(f'{out}/complex.pre.bed', [(c, s, e, '+'.join(n)) for c, s, e, n in cm])
log(f'complex: {len(cx)} genes, {len(cx) - len(miss)} placed, {len(cm)} regions after merging overlapping windows')
res.append(stats('complex.pre', cm))
with open(f'{out}/regions.stats.tsv', 'w') as o:
    o.write('set\tregions\tmin_bp\tmedian_bp\tmax_bp\tbp_covered\tunder_10kb\n')
    for r in res: o.write('\t'.join(map(str, r)) + '\n')
