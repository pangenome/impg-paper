#!/usr/bin/env python3
"""Coverage of one haplotype in a region over the median of the other regions of the same person (median, smallest and largest of the people), for the regions with the lowest and highest values. No truth. Usage: regdepth.py INPUT TEST PROCESSES > table"""
import os, sys, numpy as np, depth
from concurrent.futures import ProcessPoolExecutor
if __name__ == '__main__':
    inp, t, n = sys.argv[1], sys.argv[2], int(sys.argv[3]); reg = sorted(f[:-4] for f in os.listdir(f'{depth.G}/feat/{inp}/{t}') if f.endswith('.npz'))
    with ProcessPoolExecutor(n) as ex: W = {r: (b, d) for r, b, d in ex.map(depth.core, [(inp, t, r) for r in reg]) if d}
    S = sorted({s for _, d in W.values() for s in d}); med = {s: np.median([d[s] for _, d in W.values() if s in d]) for s in S}; print('input', 'test', 'region', 'bases of nodes that all have once', 'coverage over the median of the person: median', 'smallest', 'largest', sep='\t')
    for r, (b, d) in sorted(W.items(), key=lambda x: np.median([v / med[s] for s, v in x[1][1].items()])): v = np.array([x / med[s] for s, x in d.items()]); print(inp, t, r, b, *(f'{x:.2f}' for x in (np.median(v), v.min(), v.max())), sep='\t')
