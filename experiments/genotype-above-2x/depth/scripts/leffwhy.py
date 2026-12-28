#!/usr/bin/env python3
"""In which regions a smaller share of expected reads on sequence without GRCh38 changes right haplotypes (tune). Usage: leffwhy.py INPUT PROCESSES RULE"""
import sys, collections, numpy as np, ev, leff
from concurrent.futures import ProcessPoolExecutor
if __name__ == '__main__':
    inp, n, rule = sys.argv[1], int(sys.argv[2]), sys.argv[3]; P = ev.harness.part('cmrg-1X'); D = collections.defaultdict(lambda: collections.defaultdict(lambda: [0, 0]))
    with ProcessPoolExecutor(n) as ex:
        for l, (t, r, S, o) in ex.map(leff.one, [(None, inp, t, r, False) for t in ev.CMRG for r in P if P[r] == 'tune'], chunksize=1):
            d = o[rule][1].astype(int) - o['all 1'][1]; D[r][t][0] += int(d[d > 0].sum()); D[r][t][1] += int(-d[d < 0].sum())
    for r in sorted(D, key=lambda r: -sum(x[1] for x in D[r].values())): 
        if any(sum(x) for x in D[r].values()): print(rule, r, *(f'+{D[r][t][0]} -{D[r][t][1]}' for t in ev.CMRG), sep='\t')
