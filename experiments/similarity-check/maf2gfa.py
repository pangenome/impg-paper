#!/usr/bin/env python3
"""POA alignment of impg (MAF) as a GFA without gfaffix: one node per column and base, then runs of columns with the same grouping of
rows joined. Two sequences share a base in this graph exactly when they have the same base in the same column.
Usage: maf2gfa.py IN.maf OUT.gfa"""
import sys, numpy as np
rows = [l.split() for l in open(sys.argv[1]) if l.startswith("s ")]
M = np.array([np.frombuffer(r[6].encode(), np.uint8) for r in rows])
label = np.full(M.shape, -1, np.int32)
for b in np.unique(M):
    if b != ord("-"): m = M == b; label = np.where(m, m.argmax(0), label)  # first row with the same base
start = np.flatnonzero(np.r_[True, (label[:, 1:] != label[:, :-1]).any(0)]); end = np.r_[start[1:], M.shape[1]]
node, out, paths, edges = 0, [], [[] for _ in rows], set()
for s, e in zip(start, end):
    ids = {}
    for r, k in enumerate(label[:, s]):
        if k < 0: continue
        if k not in ids: node += 1; ids[k] = node; out.append(f"S\t{node}\t{M[k, s:e].tobytes().decode()}")
        if paths[r]: edges.add((paths[r][-1], ids[k]))
        paths[r].append(ids[k])
with open(sys.argv[2], "w") as f:
    print("H\tVN:Z:1.0", *out, *(f"L\t{a}\t+\t{b}\t+\t0M" for a, b in sorted(edges)), sep="\n", file=f)
    for r, p in zip(rows, paths):
        st, n, tot = int(r[2]), int(r[3]), int(r[5]); a = st if r[4] == "+" else tot - st - n
        print(f"P\t{r[1]}:{a}-{a + n}\t{','.join(f'{x}+' for x in p)}\t*", file=f)
