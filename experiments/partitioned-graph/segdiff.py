#!/usr/bin/env python3
"""Where do two GFAs of the same sequences differ? segdiff.py A.gfa B.gfa
For each path present in both, compares the node boundaries along the path (positions where one segment ends and the next begins).
Prints per path: boundaries in A, in B, shared, and the first 3 positions where only one has a boundary; then totals."""
import sys
def load(fn):
    seglen, paths = {}, {}
    for line in open(fn):
        if line[0] == 'S':
            f = line.rstrip('\n').split('\t', 3); seglen[f[1]] = len(f[2])
        elif line[0] == 'P':
            f = line.rstrip('\n').split('\t', 3); paths[f[1]] = f[2]
    out = {}
    for name, steps in paths.items():
        pos, b = 0, set()
        for s in steps.split(','):
            pos += seglen[s[:-1]]; b.add(pos)
        out[name] = b
    return out
a, b = load(sys.argv[1]), load(sys.argv[2])
ta = tb = ts = same = 0
for name in sorted(set(a) & set(b)):
    x, y = a[name], b[name]; s = len(x & y); ta += len(x); tb += len(y); ts += s
    if x == y: same += 1; continue
    d = sorted(x ^ y)
    print(f'{name}\tA {len(x)}\tB {len(y)}\tshared {s}\tdiffer {len(d)}\tfirst {",".join(map(str, d[:3]))}\tlast {d[-1]}')
print(f'TOTAL paths in both {len(set(a) & set(b))}\tidentical {same}\tonly A {len(set(a) - set(b))}\tonly B {len(set(b) - set(a))}\tboundaries A {ta}\tB {tb}\tshared {ts}')
