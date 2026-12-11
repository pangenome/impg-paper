#!/usr/bin/env python3
"""Coverage of impg partition output. Usage: partition_stats.py PARTITIONS.bed SEQUENCES.fai
PARTITIONS.bed: BED4 (sequence, start, end, partition). Prints one TSV row: partitions, intervals, sequences, total bp,
bp written (sum of interval lengths), bp covered (union), uncovered bp, bp in two or more partitions."""
import collections, sys, time
bedf, fai = sys.argv[1:3]
lens = {l.split('\t')[0]: int(l.split('\t')[1]) for l in open(fai)}
iv, parts = collections.defaultdict(list), set()
for l in open(bedf):
    f = l.rstrip('\n').split('\t')
    if f[0] not in lens: sys.exit(f'{f[0]} of {bedf} is not in {fai}')
    iv[f[0]].append((int(f[1]), int(f[2]))); parts.add(f[3])
written = covered = multi = 0
for s, x in iv.items():
    ev = sorted([(a, 1) for a, b in x] + [(b, -1) for a, b in x])
    d, last = 0, None
    for p, e in ev:
        if last is not None and p > last:
            covered += (p - last) * (d >= 1); multi += (p - last) * (d >= 2)
        d += e; last = p
    written += sum(b - a for a, b in x)
total = sum(lens.values())
print('partitions\tintervals\tsequences\ttotal_bp\twritten_bp\tcovered_bp\tuncovered_bp\tbp_in_2plus_partitions')
print(f'{len(parts)}\t{sum(map(len, iv.values()))}\t{len(lens)}\t{total}\t{written}\t{covered}\t{total - covered}\t{multi}')
print(f"[{time.strftime('%F %T %Z')}] partition_stats {bedf}: {len(parts)} partitions, covered {covered} of {total} bp", file=sys.stderr)
