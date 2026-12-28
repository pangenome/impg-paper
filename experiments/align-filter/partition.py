"""One row per filter: partitions, bases in none and in two or more, and how much sequence sits in partitions that hold windows of 10 kb or more of two or more S288C chromosomes.
Usage: python3 -I partition.py FAI NAME=partitions.bed ..."""
import sys
from collections import defaultdict
L = {f[0]: int(f[1]) for f in (l.split('\t') for l in open(sys.argv[1]))}
print('filter\tpartitions\tintervals\tbases_in_none\tbases_in_two_or_more\tpartitions_of_10_or_more_haplotypes\tpartitions_with_several_chromosomes\ttheir_bases\ttheir_S288C_bases\tlongest_partition_bases\tmedian_bases_per_haplotype_of_the_longest')
for a in sys.argv[2:]:
    n, p = a.split('='); iv, part = defaultdict(list), defaultdict(list)
    for l in open(p):
        s, x, y, k = l.rstrip('\n').split('\t')[:4]; x, y = int(x), int(y); assert s in L, s
        iv[s].append((x, y)); part[k].append((s, y - x))
    none = two = 0
    for s, t in L.items():
        ev = sorted([(x, 1) for x, _ in iv[s]] + [(y, -1) for _, y in iv[s]]); d = last = 0
        for q, e in ev + [(t, 0)]: none += (q - last) * (d == 0); two += (q - last) * (d > 1); d += e; last = q
    many = []; big = max(part, key=lambda k: sum(b for _, b in part[k]))
    for k, v in part.items():
        c = defaultdict(int)
        for s, b in v:
            if s.startswith('S288C#0#'): c[s] += b
        if sum(b >= 10000 for b in c.values()) > 1: many.append((sum(b for _, b in v), sum(c.values())))
    h = defaultdict(int)
    for s, b in part[big]: h['#'.join(s.split('#')[:2])] += b
    print(n, len(part), sum(map(len, iv.values())), none, two, sum(len({'#'.join(s.split('#')[:2]) for s, _ in v}) >= 10 for v in part.values()), len(many), sum(b for b, _ in many), sum(b for _, b in many), sum(b for _, b in part[big]), sorted(h.values())[len(h) // 2], sep='\t')
