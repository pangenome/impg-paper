#!/usr/bin/env python3
# Haplotypes with a homolog per species along the reference, from impg depth region mode (-b, one column per sample,
# each cell the ';'-separated homologous sequences seq:start-end or NA). A haplotype is SAMPLE#HAP of a cell sequence.
# Usage: species_depth.py DEPTH.tsv SPECIES.tsv BIN > OUT.tsv
# Output: chrom, start, end, then per species the bp-weighted mean (over the bp of the bin with rows) number of its haplotypes with a homolog in the bin.
import sys, collections
dep, spf, B = sys.argv[1], sys.argv[2], int(sys.argv[3])
log = lambda m: print(f'species_depth: {m}', file=sys.stderr, flush=True)
sp = dict(l.rstrip('\n').split('\t') for l in open(spf) if l.strip())
species = list(dict.fromkeys(sp.values()))
log(f'{dep}, {len(sp)} haplotypes of {len(species)} species, bin {B} bp')
acc = collections.defaultdict(lambda: [0.0] * len(species))
cov = collections.defaultdict(lambda: [None, None, 0])  # first bp, last bp, bp with rows
rows = bp = 0; unknown = set()
with open(dep) as f:
    head = f.readline().rstrip('\n').split('\t')
    assert head[:4] == ['#ref_seq', 'ref_start', 'ref_end', 'depth'], head
    for l in f:
        c = l.rstrip('\n').split('\t'); chrom, s, e = c[0], int(c[1]), int(c[2])
        haps = {'#'.join(x.split('#')[:2]) for cell in c[4:] if cell != 'NA' for x in cell.split(';')}
        unknown |= haps - sp.keys()
        n = [sum(sp.get(h) == s_ for h in haps) for s_ in species]
        rows += 1; bp += e - s
        for b in range(s // B, (e - 1) // B + 1):
            o = min(e, (b + 1) * B) - max(s, b * B)
            a = acc[(chrom, b)]
            for i, v in enumerate(n): a[i] += v * o
            k = cov[(chrom, b)]; k[0] = max(s, b * B) if k[0] is None else min(k[0], max(s, b * B)); k[1] = max(k[1] or 0, min(e, (b + 1) * B)); k[2] += o
if unknown: sys.exit(f'species_depth: haplotypes missing from {spf}: {sorted(unknown)}')
print('chrom\tstart\tend\t' + '\t'.join(species))
for (chrom, b), a in sorted(acc.items(), key=lambda k: (k[0][0], k[0][1])):
    k = cov[(chrom, b)]
    if k[2] != k[1] - k[0]: sys.exit(f'species_depth: {chrom} bin {b}: {k[2]} bp of rows over {k[1] - k[0]} bp (overlapping or missing rows)')
    print(f'{chrom}\t{k[0]}\t{k[1]}\t' + '\t'.join(f'{v / k[2]:.3f}' for v in a))
log(f'{rows} intervals, {bp} bp, {len(acc)} bins')
