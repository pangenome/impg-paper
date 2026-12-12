#!/usr/bin/env python3
"""Windows whose score A status differs between two runs, per sample (windows matched by name; mosaic parts can differ).
Usage: 05-diff.py RUN_A_DIR RUN_B_DIR SAMPLE...   (prints sample, window, bp, status and call in A and in B, then bp totals)"""
import sys
a, b, samples = sys.argv[1], sys.argv[2], sys.argv[3:]
R = {'both_correct': 2, 'one_correct': 1, 'none_correct': 0}
def load(d):
    t = [l.rstrip('\n').split('\t') for l in open(f'{d}/score/windows.tsv')]
    return {(r[0], r[2]): r for r in t[1:]}
A, B = load(a), load(b)
for s in samples:
    up = down = 0
    for k in sorted(set(A) | set(B)):
        if k[0] != s: continue
        x, y = A.get(k), B.get(k)
        if x and y and x[4] == y[4] and x[5:7] == y[5:7]: continue
        bp = int((x or y)[3]); rx, ry = R.get(x[4] if x else '', -1), R.get(y[4] if y else '', -1)
        if ry > rx: up += bp
        if ry < rx: down += bp
        print(s, k[1], bp, *(f'{r[4]} {r[5]}/{r[6]}' if r else 'absent' for r in (x, y)), sep='\t')
    print(f'# {s}: B better on {up} bp, worse on {down} bp')
