#!/usr/bin/env python3
"""Calls of the rules mate-pairs and mate-pairs-ties for any test, from the features, the reads and the graphs (or the SYNG walks), without looking at the true haplotypes.
Usage: call.py PROCESSES INPUT TEST OUT.tsv.gz [mate-pairs|mate-pairs-ties]     INPUT = impgd (FastGA), impgw (wfmash) or syng, TEST as in harness.py
Out: test, sample, region, name_1, name_2 (the first one has the higher cosine alone), score (likelihood, ln)"""
import collections, glob, gzip, os, subprocess, sys, tarfile, tempfile, time, numpy as np
from concurrent.futures import ProcessPoolExecutor
import ties as k, lab
from final import likelihood
from pattern import words
from reason import graph, COMP, CODE
from wread import Words, SWords
M = '/moosefs/guarracino/impg-paper'; PANEL = {'cmrg-1X': 'cmrg-hprc', 'cmrg-2X': 'cmrg-hprc', 'cmrg-5X': 'cmrg-hprc', 'cmrg-new': 'cmrg-hgsvc', 'sv-new': 'sv-hprc'}   # tests that share the panel of another test
GRAPH = {'cmrg-hprc': f'{M}/genotype-human-new/cmrg-hprc/graphs', 'cmrg-hgsvc': f'{M}/genotype-human-new/cmrg-new/graphs', 'sv-hprc': f'{M}/genotype-human-new/sv-new/graphs', 'sv-hgsvc': f'{M}/genotype-human-sv/graphs'}; READS = {'impgd': 'graph', 'impgw': 'graph-wfmash', 'syng': 'syng'}
def once(g, names):   # words of 150 bases that every candidate holds exactly once
    S, P = graph(g); assert sorted(P) == names; n = None
    for x in names: h, c = np.unique(words(CODE[np.concatenate([S[y] if y > 0 else COMP[S[-y]][::-1] for y in P[x]])].astype(np.int64), 150), return_counts=True); h = h[c == 1]; n = h if n is None else np.intersect1d(n, h, assume_unique=True)
    return len(n)
def job(a):
    inp, t, r, rule = a; p = PANEL.get(t, t); R = k.Region(inp, r, tests=(t,), truth=False); z = np.load(f'{k.G}/feat/{inp}/{t}/{r}.npz'); n = z['isnode']; f = f'{k.G}/feat/reads/{READS[inp]}/{t}/{r}.tsv.gz'
    with tempfile.TemporaryDirectory(prefix='ties.') as w:
        open(f'{w}/hidden', 'w').write('\n'.join(z['keys'][n & ~z['kept']])); open(f'{w}/people', 'w').write('\n'.join(R.people))
        if inp == 'syng':
            with tarfile.open(glob.glob(f"{M}/genotype-human-new/dump/pos/{p}/{r.split('_')[0]}.*.tar.gz")[0]) as b: x = b.extractfile(f'./grch38_1_{r}.tsv').read()
            open(f'{w}/walks', 'wb').write(x); assert ['{}:{}-{}({})'.format(*l.split('\t')[1:5]) for l in x.decode().splitlines() if l[0] == 'W'] == R.names
            subprocess.run([f'{k.O}/bin/swords', f'{w}/walks', f'{w}/hidden', f'{w}/people', f'{w}/out', f], check=True, stdout=subprocess.DEVNULL); W = SWords(R, (t,), f'{w}/out')
        else: g = f'{GRAPH[p]}/{inp}/{r}/g.gfa'; subprocess.run([f'{k.O}/bin/words', g, f'{w}/hidden', f'{w}/people', f'{w}/out', f], check=True, stdout=subprocess.DEVNULL); W = Words(R, (t,), f'{w}/out', once(g, R.names))
    c, own, _ = R.base(t); L = likelihood(R, W, t); q = lab.lex(R, t, c, L, k.EPS if rule == 'mate-pairs-ties' else 2 if inp == 'syng' else .1); o = []
    for i, x in enumerate(q): a, b = sorted((R.i[x], R.j[x]), key=lambda y: -round(own[i, y], 12)); o.append((t, R.people[i], r, R.names[a], R.names[b], round(float(L[i, x]), 6)))
    return o
if __name__ == '__main__':
    n, inp, t, out = int(sys.argv[1]), *sys.argv[2:5]; rule = sys.argv[5] if len(sys.argv) > 5 else 'mate-pairs'; assert rule in ('mate-pairs', 'mate-pairs-ties'); t0 = time.time(); P = sorted((os.path.basename(f)[:-4] for f in glob.glob(f'{k.G}/feat/{inp}/{t}/*.npz')), key=lambda r: int(r.split('_')[1]) - int(r.split('_')[2])); print(f'{inp} {t} {rule}: regions {len(P)}', flush=True)
    with ProcessPoolExecutor(n) as ex, gzip.open(out, 'wt') as f: v = [x for y in ex.map(job, [(inp, t, r, rule) for r in P]) for x in y]; print('test', 'sample', 'region', 'name_1', 'name_2', 'score', sep='\t', file=f); [print(*x, sep='\t', file=f) for x in v]
    print(f'{inp} {t} {rule}: calls {len(v)}, people {len({x[1] for x in v})}, regions {len({x[2] for x in v})}, {time.time() - t0:.0f} s', flush=True)
