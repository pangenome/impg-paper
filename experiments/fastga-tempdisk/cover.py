#!/usr/bin/env python3
"""bp of the S288C#0 nuclear contigs (all but S288C#0#chrMT) covered by each non-S. cerevisiae haplotype, counting the
S288C#0 side of every record between S288C#0 and that haplotype in either direction (union of intervals).
Same rule as the any_kudriavzevii sum of paf_stats.py's kud_cover.tsv. Usage: cover.py PAF SPECIES.tsv > TSV"""
import collections, sys, time
paf, spf = sys.argv[1:3]
sp = dict(l.rstrip('\n').split('\t') for l in open(spf) if l.strip())
non = {h for h in sp if sp[h] != 'Saccharomyces cerevisiae'}
hap = lambda s: '#'.join(s.split('#')[:2])
iv, n = collections.defaultdict(list), 0
for l in open(paf):
    f = l.split('\t', 9); n += 1
    for a, s, e, b in ((f[0], f[2], f[3], f[5]), (f[5], f[7], f[8], f[0])):
        if hap(a) == 'S288C#0' and a != 'S288C#0#chrMT' and hap(b) in non: iv[hap(b)].append((a, int(s), int(e)))
def union(x):
    tot, cur, ce = 0, None, -1
    for c, s, e in sorted(x):
        if c != cur: cur, ce = c, -1
        if e > ce: tot += e - max(s, ce); ce = e
    return tot
print(f"[{time.strftime('%F %T %Z')}] cover {paf}: {n} records, {sum(map(len, iv.values()))} S288C#0 intervals", file=sys.stderr)
print('haplotype\tspecies\ts288c_nuclear_bp_covered')
for h in sp:
    if h in non: print(f'{h}\t{sp[h]}\t{union(iv[h])}')
