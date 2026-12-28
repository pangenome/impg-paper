#!/usr/bin/env python3
"""Where the difference between the stored and the rebuilt cosine comes from: for the calls with the largest difference of each test, the cosine from X in float64 (rebuilt from the read file) instead of float32.
Usage: float64.py INPUT CALLS_PER_TEST PROCESSES TEST..."""
import sys
from concurrent.futures import ProcessPoolExecutor
from proof import G, rebuild
from readcheck import coverage
def look(a):
    inp, t, c = a; z, S, X, Y, _, _ = coverage(inp, t, c[0]); n = [str(x) for x in z['names']]; i, j = n.index(c[2]), n.index(c[3]); k = S.index(c[1]); return tuple(abs(float(c[9]) - rebuild(z, q[k], z['kept'])[0][i, j]) for q in (X, Y))
if __name__ == '__main__':
    inp, m, n = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); print('input', 'test', 'calls', 'largest_difference_with_float32', 'largest_difference_with_float64', sep='\t')
    for t in sys.argv[4:]:
        C = sorted((l.rstrip('\n').split('\t') for l in list(open(f'{G}/feat/graph-run/proof/{inp}.{t}.calls.tsv'))[1:]), key=lambda c: -abs(float(c[9]) - float(c[10])))[:m]
        with ProcessPoolExecutor(n) as ex: v = list(ex.map(look, [(inp, t, c) for c in C]))
        print(inp, t, len(v), *(f'{max(x[k] for x in v):.2e}' for k in (0, 1)), sep='\t', flush=True)
