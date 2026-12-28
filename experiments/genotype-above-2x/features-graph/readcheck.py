#!/usr/bin/env python3
"""Check of the read files: node coverage and edge counts of every person rebuilt from feat/reads/graph[-wfmash]/TEST/REGION.tsv.gz against X of feat/INPUT/TEST/REGION.npz.
Usage: readcheck.py INPUT PROCESSES TEST...   Out: graph-run/proof/INPUT.TEST.reads.tsv (one row per region), one summary row per test on stdout"""
import os, re, sys, numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor
from features import G, edge, harness, name, size
def coverage(inp, t, r):   # X of the npz and Y = X in float64 from the read file, for all people
    z = np.load(f'{G}/feat/{inp}/{t}/{r}.npz'); at = {str(k): i for i, k in enumerate(z['keys'])}; L = z['length']; X = z['X'].astype(float); Y = np.zeros(X.shape); S = [str(s) for s in z['samples']]; lost = 0
    d = pd.read_csv(f"{G}/feat/reads/graph{'-wfmash' if inp == 'impgw' else ''}/{t}/{r}.tsv.gz", sep='\t', dtype={k: 'category' for k in ('sample', 'read', 'path')})
    d['w'] = d.records / d.groupby(['sample', 'read', 'mate', 'read_start', 'read_end'], observed=True).records.transform('sum')   # share of each record: 1 / (records of the same read and read interval)
    who = np.array([S.index(s) for s in d['sample'].cat.categories])[d['sample'].cat.codes]; code = d.path.cat.codes.values; o = np.argsort(code, kind='stable'); cut = np.flatnonzero(np.diff(code[o], prepend=-1)); ps, pe, w = (d[k].values for k in ('path_start', 'path_end', 'w'))
    for i, j in zip(cut, [*cut[1:], len(o)]):   # all reads with the same path
        g = o[i:j]; P = [int(b) * (1 if s == '>' else -1) for s, b in re.findall('([<>])([0-9]+)', d.path.cat.categories[code[g[0]]])]; n = np.array([at[str(abs(x))] for x in P]); e = np.cumsum(L[n]); b = e - L[n]
        np.add.at(Y, (who[g][:, None], n), np.maximum(np.minimum(e, pe[g][:, None]) - np.maximum(b, ps[g][:, None]), 0) / L[n] * w[g][:, None])
        E = [at.get(name(edge(x, y)), -1) for x, y in zip(P, P[1:])]; lost += E.count(-1) * len(g); E = np.array([x for x in E if x >= 0], int); np.add.at(Y, (who[g][:, None], E), w[g][:, None])
    return z, S, X, Y, len(d), lost
def region(a):
    z, S, X, Y, n, lost = coverage(*a); return a[2], len(S), n, lost, int(((X > 0) != (Y > 0)).sum()), np.max(np.abs(X - Y) / np.maximum(X, 1e-9), initial=0, where=(X > 0) | (Y > 0))
if __name__ == '__main__':
    inp, n, tests = sys.argv[1], int(sys.argv[2]), sys.argv[3:]; os.makedirs(f'{G}/feat/graph-run/proof', exist_ok=True); H = 'people', 'alignments_of_reads', 'edges_of_reads_on_no_candidate', 'features_with_reads_in_one_file_only', 'largest_relative_difference_of_X'; print('input', 'test', 'regions', *H, sep='\t', flush=True)
    for t in tests:
        with ProcessPoolExecutor(n) as ex: rows = list(ex.map(region, [(inp, t, r) for r in sorted(harness.regions(t), key=size)[::-1] if os.path.exists(f'{G}/feat/{inp}/{t}/{r}.npz')]))
        with open(f'{G}/feat/graph-run/proof/{inp}.{t}.reads.tsv', 'w') as f: print('region', *H, sep='\t', file=f); [print(*x, sep='\t', file=f) for x in rows]
        print(inp, t, len(rows), *(sorted({x[1] for x in rows})), *(sum(x[k] for x in rows) for k in (2, 3, 4)), f'{max(x[5] for x in rows):.2e}', sep='\t', flush=True)
