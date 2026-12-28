#!/usr/bin/env python3
"""The syncmers of every candidate with their places, from the position files of the SYNG dumps, checked against the copies of the feature file.
Usage: walks.py TEST PROCESSES   Out: walks/TEST/REGION.npz (ptr, node, edge = rows of the features, pos). cmrg-1X, cmrg-2X and cmrg-5X use those of cmrg-hprc."""
import sys, glob, io, os, tarfile
from concurrent.futures import ProcessPoolExecutor
from common import *
SAME = {'cmrg-new': 'cmrg-hgsvc', 'sv-new': 'sv-hprc'}; DUMP = f'{G[:G.rindex("/")]}/genotype-human-new/dump/pos'   # tests with the same panel
def one(a):
    t, c, rs = a; n = 0
    with tarfile.open(sorted(glob.glob(f'{DUMP}/{SAME.get(t, t)}/{c}.*.tar.gz'))[0]) as tar:
        want = {f'./grch38_1_{r}.tsv': r for r in rs}
        for f in tar:
            if f.name not in want: continue
            r = want[f.name]; z = np.load(f'{G}/feat/syng/{t}/{r}.npz'); M, s, keys = z['M'], z['isnode'], z['keys']; node = {int(k): q for q, k in enumerate(keys) if s[q]}; edge = {tuple(map(int, str(k).split(','))): q for q, k in enumerate(keys) if not s[q]}; o = {}
            for l in io.TextIOWrapper(tar.extractfile(f)):
                if l[0] == 'W': x = l.rstrip('\n').split('\t'); v = np.array([tuple(map(int, y.split(':'))) for y in x[5].split(',')]); o[f'{x[1]}:{x[2]}-{x[3]}({x[4]})'] = v
            ptr, N, E, P = [0], [], [], []
            for q, m in enumerate(z['names']):
                v = o[str(m)]; a = v[:, 0].tolist(); g = [node[abs(x)] for x in a]; e = [edge[min((x, y), (-y, -x))] for x, y in zip(a, a[1:])] + [-1]; assert (np.bincount(g + e[:-1], minlength=len(keys)) == M[q]).all(), (r, m); N += g; E += e; P += v[:, 1].tolist(); ptr.append(len(N))
            np.savez(f'{W}/walks/{t}/{r}.npz', ptr=np.array(ptr), node=np.array(N), edge=np.array(E), pos=np.array(P)); n += 1
    assert n == len(rs), (c, n, len(rs)); return n
if __name__ == '__main__':
    t = sys.argv[1]; os.makedirs(f'{W}/walks/{t}', exist_ok=True); R = collections.defaultdict(list); [R[os.path.basename(f).split('_')[0]].append(os.path.basename(f)[:-4]) for f in glob.glob(f'{G}/feat/syng/{t}/*.npz')]; log(f'start: {t}, {sum(map(len, R.values()))} regions')
    with ProcessPoolExecutor(int(sys.argv[2])) as ex: log(f'end: {sum(ex.map(one, [(t, c, rs) for c, rs in sorted(R.items(), key=lambda x: -len(x[1]))]))} regions, the walks have the copies of the feature file on every candidate')
