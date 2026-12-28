#!/usr/bin/env python3
"""How many counts change because impg counts a syncmer once per read, also when the read holds it twice (impg map -o pack), while candidates and edges count every copy.
Usage: twice.py TEST PROCESSES"""
import collections, glob, gzip, os, sys, numpy as np
from concurrent.futures import ProcessPoolExecutor
T, NP = sys.argv[1], int(sys.argv[2]); F = '/moosefs/guarracino/impg-paper/genotype-above-2x/feat'
def one(r):
    z = np.load(f'{F}/syng/{T}/{r}.npz'); n = z['isnode']; k = z['keys'][n].tolist(); kept = z['kept'][n]; S = z['samples'].tolist(); more = {s: collections.Counter() for s in S}
    for l in gzip.open(f'{F}/reads/syng/{T}/{r}.tsv.gz', 'rt'):
        if l[0] == '#': continue
        f = l.rstrip('\n').split('\t'); w = [p.split(':')[0].lstrip('-') for p in f[4].split(',')]
        if len(set(w)) < len(w): more[f[0]].update({a: c - 1 for a, c in collections.Counter(w).items() if c > 1})
    d = np.array([[more[s][a] for a in k] for s in S]); x = z['X'][:, n]; two = (z['M'][:, n] > 1).any(0)
    return r, (d[:, kept] > 0).sum(), (x[:, kept] > 0).sum(), d[:, kept].sum(), x[:, kept].sum(), (d[:, kept] > 0).any(0).sum(), kept.sum(), (d[:, kept] > 0).any(1).sum(), len(S), (two & kept).sum(), (x[:, kept] >= 0).any() and d[:, kept & two].sum()
with ProcessPoolExecutor(NP) as ex: R = list(ex.map(one, sorted(os.path.basename(p)[:-4] for p in glob.glob(f'{F}/syng/{T}/*.npz'))))
a = np.array([x[1:] for x in R], float).sum(0).astype(int); print(f'{T}: syncmers after the mask. Person-syncmer counts that a repeat in one read would raise {a[0]} of {a[1]} above 0 ({100 * a[0] / a[1]:.3f}%), {a[2]} copies not counted against {a[3]} counted, on {a[4]} of {a[5]} syncmers, in {a[6]} of {a[7]} person-regions, {sum(x[1] > 0 for x in R)} of {len(R)} regions. Syncmers with two copies or more on a candidate {a[8]}, copies not counted on them {a[9]}')
for x in sorted(R, key=lambda x: -x[3])[:10]: print(f'{x[0]}\tcopies not counted {int(x[3])}\tcounted {int(x[4])}\tsyncmers {x[5]} of {x[6]}')
