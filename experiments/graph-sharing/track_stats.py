#!/usr/bin/env python3
"""Summary of sharing tracks: bp, mean haplotypes per base, % of bp on nodes of all haplotypes, and per species the
mean haplotypes per base. Usage: track_stats.py SPECIES.tsv NAME=TRACK.tsv ... > OUT.tsv"""
import sys
sp = dict(l.rstrip('\n').split('\t') for l in open(sys.argv[1]) if l.strip())
species = list(dict.fromkeys(sp.values())); nh = len(sp)
print('graph\tbp\tmean_haplotypes\tpct_all_' + str(nh) + '\t' + '\t'.join('mean_' + s.split()[1] for s in species))
for a in sys.argv[2:]:
    name, p = a.split('=', 1)
    rows = [l.rstrip('\n').split('\t') for l in open(p)][1:]
    L = sum(int(r[1]) - int(r[0]) for r in rows)
    m = sum((int(r[1]) - int(r[0])) * int(r[2]) for r in rows) / L
    allbp = sum(int(r[1]) - int(r[0]) for r in rows if int(r[2]) == nh)
    per = [sum((int(r[1]) - int(r[0])) * sum(sp[h] == s for h in r[3].split(',')) for r in rows) / L for s in species]
    print(f'{name}\t{L}\t{m:.3f}\t{100 * allbp / L:.1f}\t' + '\t'.join(f'{v:.3f}' for v in per))
