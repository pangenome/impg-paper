#!/usr/bin/env python3
"""Compare two sharing tracks (sharing_track.py) of the same reference path, base by base.
Usage: compare_tracks.py A.track.tsv B.track.tsv MIN_RUN
Prints: bp where B has all haplotypes and A has fewer; per haplotype, bp of those where A misses it; and the runs of
at least MIN_RUN bp where B has all haplotypes and A misses the same set (start, end, missing)."""
import collections, sys
a, b, minrun = sys.argv[1], sys.argv[2], int(sys.argv[3])
def load(p):
    r = [l.rstrip('\n').split('\t') for l in open(p)][1:]
    return [(int(x[0]), int(x[1]), set(x[3].split(','))) for x in r]
A, B = load(a), load(b)
allh = set().union(*(x[2] for x in B))
L = A[-1][1]
assert L == B[-1][1], (L, B[-1][1])
i = j = pos = 0; miss = collections.Counter(); tot = 0; runs = []; cur = None
while pos < L:
    while A[i][1] <= pos: i += 1
    while B[j][1] <= pos: j += 1
    e = min(A[i][1], B[j][1])
    if B[j][2] == allh and A[i][2] != allh:
        m = tuple(sorted(allh - A[i][2])); tot += e - pos
        for h in m: miss[h] += e - pos
        if cur and cur[2] == m and cur[1] == pos: cur[1] = e
        else:
            if cur: runs.append(cur)
            cur = [pos, e, m]
    else:
        if cur: runs.append(cur); cur = None
    pos = e
if cur: runs.append(cur)
print(f'# {L} bp; B all {len(allh)} haplotypes and A fewer: {tot} bp')
for h, v in miss.most_common(): print(f'# missing in A: {h}\t{v}')
print('start\tend\tlength\tmissing')
for s, e, m in runs:
    if e - s >= minrun: print(f'{s}\t{e}\t{e - s}\t{",".join(m)}')
