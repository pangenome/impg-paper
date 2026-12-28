#!/usr/bin/env python3
"""Local depth: for every feature that differs between candidates, the reads on the features around it that most candidates share, seen and expected (nodes from nodes, edges from edges with SYNG, all from nodes on a graph).
Around = within B bases on the walk of every candidate that holds the feature, mean over its places. Shared = on at least 80% of the candidates and not masked. On a graph a node counts with its bases / 150.
Usage: local.py PROCESSES   Out: local/REGION.npz, INPUT.var = rows of the features, INPUT.WINDOW.TEST.O = reads seen (people x features), INPUT.WINDOW.E = copies expected (2 x mean copies of the shared features), both summed over the window"""
import os, sys
os.environ['OMP_NUM_THREADS'] = os.environ['OPENBLAS_NUM_THREADS'] = '1'
import glob, io, re, tarfile, time
from concurrent.futures import ProcessPoolExecutor
import scipy.sparse as sp
from like import *
WIN = (150, 300, 600, 1200); GR = f'{G[:G.rindex("/")]}/genotype-human-new/cmrg-hprc/graphs'; POS = f'{G[:G.rindex("/")]}/genotype-human-new/dump/pos/cmrg-hprc'
def edge(a, b): return min((a, b), (-b, -a))
def walks(i, r, names):   # signed nodes and their first base on every candidate, in the order of names
    o = {}
    if i == 'syng':
        with tarfile.open(glob.glob(f'{POS}/{r.split("_")[0]}.*.tar.gz')[0]) as t:
            for l in io.TextIOWrapper(t.extractfile(f'./grch38_1_{r}.tsv')):
                if l[0] == 'W': f = l.rstrip('\n').split('\t'); w = np.array([tuple(map(int, a.split(':'))) for a in f[5].split(',')]); o[f'{f[1]}:{f[2]}-{f[3]}({f[4]})'] = (w[:, 0], w[:, 1])
    else:
        ln = {}
        for l in open(f'{GR}/{i}/{r}/g.gfa'):
            c = l.rstrip('\n').split('\t')
            if c[0] == 'S': ln[int(c[1])] = len(c[2])
            elif c[0] == 'P': v = np.array([int(x[:-1]) * (1 if x[-1] == '+' else -1) for x in c[2].split(',')]); o[c[1]] = (v, None)
        o = {n: (v, np.concatenate([[0], np.cumsum([ln[abs(x)] for x in v])[:-1]])) for n, (v, _) in o.items()}
    return [o[n] for n in names]
def one(r):
    out = {}
    for i in INP:
        z = np.load(f'{G}/feat/{i}/cmrg-hprc/{r}.npz'); M = z['M']; H = len(M); keys = [str(k) for k in z['keys']]; s = z['isnode']; n = (M > 0).sum(0); q = np.flatnonzero(M.min(0) != M.max(0)); var = np.full(M.shape[1], -1); var[q] = np.arange(len(q)); sh = z['kept'] & (n >= .8 * H); ln = z['length']
        node = {int(k): a for a, k in enumerate(keys) if s[a]}; ed = {}
        for a, k in enumerate(keys):
            if not s[a]: x = tuple(map(int, k.split(','))) if i == 'syng' else edge(*(int(b[1:]) * (1 if b[0] == '>' else -1) for b in re.findall('[<>][0-9]+', k))); ed[x] = a
        occ = np.zeros(len(q)); XT = {t: np.load(f'{G}/feat/{i}/{t}/{r}.npz')['X'].astype(float) for t in DEP}; wt = np.maximum(ln, 1) / 150 if i != 'syng' else np.ones(len(ln)); E = {b: np.zeros(len(q)) for b in WIN}; O = {(b, t): np.zeros((len(q), len(XT[t]))) for b in WIN for t in DEP}; cp = 2 * M.mean(0)
        for v, p in walks(i, r, [str(x) for x in z['names']]):
            f = np.array([node[abs(int(x))] for x in v]); mid = p + ln[f] / 2; g = np.array([ed[edge(int(a), int(b))] for a, b in zip(v, v[1:])], int); gm = (mid[:-1] + mid[1:]) / 2
            for a, m, ref, rm in ((f, mid, f, mid), (g, gm, g if i == 'syng' else f, gm if i == 'syng' else mid)):
                k = var[a]; ok = k >= 0; k = k[ok]; c = sh[ref]; rf, rp = ref[c], rm[c]
                if len(k) == 0: continue
                np.add.at(occ, k, 1); u = np.argsort(k, kind='stable'); ks, st = np.unique(k[u], return_index=True); lim = {b: (np.searchsorted(rp, m[ok] - b)[u], np.searchsorted(rp, m[ok] + b, 'right')[u]) for b in WIN}
                add = lambda y, l: np.add.reduceat(y[l[1]] - y[l[0]], st, axis=0)   # sums over the window of every place, then over the places of a feature
                y = np.concatenate([[0], np.cumsum(cp[rf] * wt[rf])])
                for b in WIN: E[b][ks] += add(y, lim[b])
                for t in DEP:
                    y = np.zeros((len(rf) + 1, len(XT[t]))); np.cumsum((XT[t][:, rf] * wt[rf]).T, axis=0, out=y[1:])
                    for b in WIN: O[b, t][ks] += add(y, lim[b])
        for b in WIN: out[f'{i}.{b}.E'] = (E[b] / np.maximum(occ, 1)).astype('f4'); out |= {f'{i}.{b}.{t}.O': (O[b, t].T / np.maximum(occ, 1)).astype('f4') for t in DEP}
        out[f'{i}.var'] = q
    np.savez(f'{W}/local/{r}.npz', **out); return r, {i: float(np.median(out[f'{i}.300.E'])) if len(out[f'{i}.300.E']) else 0 for i in INP}
if __name__ == '__main__':
    os.makedirs(f'{W}/local', exist_ok=True); log(f'start: {len(REG)} regions, windows {WIN}'); t0 = time.time()
    with ProcessPoolExecutor(int(sys.argv[1])) as ex: o = list(ex.map(one, sorted(REG, key=lambda r: int(r.split('_')[1]) - int(r.split('_')[2]))))
    log(f'end: {time.time() - t0:.0f} s, expected copies of shared features within 300 bases, median feature, median region {({i: round(float(np.median([x[1][i] for x in o])), 1) for i in INP})}')
