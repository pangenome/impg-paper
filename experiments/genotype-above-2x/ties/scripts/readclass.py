#!/usr/bin/env python3
"""Read classes of every region (readclass.cpp) for the four CMRG tests of the 38 people. Usage: readclass.py PROCESSES INPUT PART...   Out: data/reads/INPUT/REGION.bin, summary data/reads/INPUT.PART.tsv"""
import os, subprocess, sys, tempfile, time, numpy as np
from concurrent.futures import ProcessPoolExecutor
import ties as k
from reason import GR
def job(a):
    inp, r = a; o = f'{k.O}/data/reads/{inp}/{r}.bin'; z = np.load(f'{k.G}/feat/{inp}/cmrg-hprc/{r}.npz'); n = z['isnode']
    with tempfile.TemporaryDirectory(prefix='ties.') as w:
        open(f'{w}/hidden', 'w').write('\n'.join(z['keys'][n & ~z['kept']])); open(f'{w}/people', 'w').write('\n'.join(z['samples'].tolist())); d = 'graph' + ('-wfmash' if inp == 'impgw' else '')
        x = subprocess.run([f'{k.O}/bin/readclass', f"{GR['cmrg-hprc']}/{inp}/{r}/g.gfa", f'{w}/hidden', f'{w}/people', o, *(f'{k.G}/feat/reads/{d}/{t}/{r}.tsv.gz' for t in k.TESTS)], check=True, capture_output=True, text=True)
    return inp, r, *x.stdout.split()
if __name__ == '__main__':
    n, inp, parts = int(sys.argv[1]), sys.argv[2], sys.argv[3:]; os.makedirs(f'{k.O}/data/reads/{inp}', exist_ok=True)
    for p in parts:
        t0 = time.time(); R = k.part(p)[::1]
        with ProcessPoolExecutor(n) as ex: v = list(ex.map(job, [(inp, r) for r in R]))
        with open(f'{k.O}/data/reads/{inp}.{p}.tsv', 'w') as f: print('input region candidates walks classes lines reads reads_without_walk records occurrences'.replace(' ', '\t'), file=f); [print(*x, sep='\t', file=f) for x in v]
        S = np.array([list(map(int, x[2:])) for x in v]); print(inp, p, 'regions', len(v), 'walks', S[:, 1].sum(), 'classes', S[:, 2].sum(), 'largest', S[:, 2].max(), 'lines', S[:, 3].sum(), 'reads', S[:, 4].sum(), 'reads without a walk', S[:, 5].sum(), 'records', S[:, 6].sum(), 'places of the walks', S[:, 7].sum(), 'seconds', round(time.time() - t0), flush=True)
