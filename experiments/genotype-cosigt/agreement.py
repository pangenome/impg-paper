#!/usr/bin/env python3
"""Per-window agreement of two tools scored by genotype_score.py: windows where both tools call both haplotypes right
(status both_correct), only the first, only the second, neither. Windows are matched by their reference interval.
Usage: agreement.py NAME_A WINDOWS_A.tsv NAME_B WINDOWS_B.tsv OUT.tsv [SAMPLE_SUFFIX_A]
SAMPLE_SUFFIX_A is stripped from the sample names of A (e.g. '.raw' for cos_recompute outputs).
Prints, per sample, window counts and bp per class, and one example window per class (the largest)."""
import collections, sys
na, fa, nb, fb, out = sys.argv[1:6]
suf = sys.argv[6] if len(sys.argv) > 6 else ''
def load(f, strip):
    d = {}
    for l in open(f):
        x = l.rstrip('\n').split('\t')
        if x[0] == 'sample': continue
        s = x[0][:-len(strip)] if strip and x[0].endswith(strip) else x[0]
        d[(s, x[2])] = (int(x[3]), x[4], x[5], x[6])
    return d
A, B = load(fa, suf), load(fb, '')
common = sorted(set(A) & set(B))
print(f'{na}: {len(A)} sample-windows, {nb}: {len(B)}, common {len(common)}; only in {na} {len(set(A) - set(B))}, only in {nb} {len(set(B) - set(A))}', file=sys.stderr)
cls = lambda a, b: {(True, True): 'both', (True, False): f'only_{na}', (False, True): f'only_{nb}', (False, False): 'neither'}[(a == 'both_correct', b == 'both_correct')]
agg = collections.defaultdict(lambda: collections.defaultdict(lambda: [0, 0, None]))
with open(out, 'w') as o:
    o.write(f'sample\twindow\twindow_bp\tclass\t{na}_status\t{na}_call\t{nb}_status\t{nb}_call\n')
    for s, w in common:
        a, b = A[(s, w)], B[(s, w)]; c = cls(a[1], b[1])
        o.write(f'{s}\t{w}\t{a[0]}\t{c}\t{a[1]}\t{a[2]}/{a[3]}\t{b[1]}\t{b[2]}/{b[3]}\n')
        g = agg[s][c]; g[0] += 1; g[1] += a[0]
        if g[2] is None or a[0] > g[2][0]: g[2] = (a[0], w, f'{na} {a[2]}/{a[3]} ({a[1]}), {nb} {b[2]}/{b[3]} ({b[1]})')
print('sample\tclass\twindows\tbp\tbp_fraction\tlargest_example')
for s in sorted(agg):
    tot = sum(g[1] for g in agg[s].values())
    for c in ['both', f'only_{na}', f'only_{nb}', 'neither']:
        g = agg[s].get(c, [0, 0, None])
        print(f'{s}\t{c}\t{g[0]}\t{g[1]}\t{g[1] / tot:.4f}\t' + (f'{g[2][1]}: {g[2][2]}' if g[2] else '-'))
