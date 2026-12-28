#!/usr/bin/env python3
"""SYNG: copies of every read on every candidate (swords.cpp) for the four CMRG tests of the 38 people. Usage: swords.py PROCESSES PART...   Out: data/words/syng/REGION.bin, summary data/words/syng.PART.tsv"""
import glob, os, subprocess, sys, tarfile, tempfile, time, numpy as np
from concurrent.futures import ProcessPoolExecutor
import ties as k
def job(r):
    o = f'{k.O}/data/words/syng/{r}.bin'; z = np.load(f'{k.G}/feat/syng/cmrg-hprc/{r}.npz'); n = z['isnode']
    with tempfile.TemporaryDirectory(prefix='ties.') as w:
        f, = glob.glob(f"/moosefs/guarracino/impg-paper/genotype-human-new/dump/pos/cmrg-hprc/{r.split('_')[0]}.*.tar.gz")
        with tarfile.open(f) as t: b = t.extractfile(f'./grch38_1_{r}.tsv').read()
        open(f'{w}/walks', 'wb').write(b); names = ['{}:{}-{}({})'.format(*l.split('\t')[1:5]) for l in b.decode().splitlines() if l[0] == 'W']; assert names == [str(x) for x in z['names']]
        open(f'{w}/hidden', 'w').write('\n'.join(z['keys'][n & ~z['kept']])); open(f'{w}/people', 'w').write('\n'.join(z['samples'].tolist()))
        x = subprocess.run([f'{k.O}/bin/swords', f'{w}/walks', f'{w}/hidden', f'{w}/people', o, *(f'{k.G}/feat/reads/syng/{t}/{r}.tsv.gz' for t in k.TESTS)], check=True, capture_output=True, text=True)
    return r, *x.stdout.split()
if __name__ == '__main__':
    os.makedirs(f'{k.O}/data/words/syng', exist_ok=True)
    for p in sys.argv[2:]:
        t0 = time.time()
        with ProcessPoolExecutor(int(sys.argv[1])) as ex: v = list(ex.map(job, k.part(p)))
        C = 'candidates starts single_starts reads reads_all_syncmers_fit reads_part pairs different_reads classes_reads classes_pairs'.split()
        with open(f'{k.O}/data/words/syng.{p}.tsv', 'w') as f: print('region', *C, sep='\t', file=f); [print(*x, sep='\t', file=f) for x in v]
        S = np.array([list(map(int, x[1:])) for x in v]).sum(0); print('syng', p, 'regions', len(v), *(f'{c} {x}' for c, x in zip(C[1:], S[1:])), 'seconds', round(time.time() - t0), flush=True)
