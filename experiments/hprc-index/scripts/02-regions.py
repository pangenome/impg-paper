#!/usr/bin/env python3
# 100 random CHM13 regions per size (10 kb, 100 kb, 1 Mb, 10 Mb) on chr1-22,X, seed 42. Usage: 02-regions.py chm13.fai > regions.tsv
import random, sys
lens = {l.split('\t')[0]: int(l.split('\t')[1]) for l in open(sys.argv[1])}
chroms = [f'CHM13#0#chr{c}' for c in list(range(1, 23)) + ['X']]
rng = random.Random(42)
print('id\tsize\tchrom\tstart\tend')
for size in (10_000, 100_000, 1_000_000, 10_000_000):
    w = [lens[c] - size for c in chroms]
    for i in range(100):
        c = rng.choices(chroms, weights=w)[0]
        s = rng.randrange(0, lens[c] - size)
        print(f'{size}_{i:03d}\t{size}\t{c}\t{s}\t{s + size}')
