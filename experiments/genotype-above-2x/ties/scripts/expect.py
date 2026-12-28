#!/usr/bin/env python3
"""Observed against expected reads on the patterns of the true pair (tune regions, the pair with the highest sum of QVs): by G and C content, hidden nodes, copies. Expected = reads per base and haplotype (patterns that every candidate holds once) x words of the pattern x copies in the pair. Usage: expect.py PROCESSES INPUT"""
import sys, numpy as np, ties as k
from concurrent.futures import ProcessPoolExecutor
from reads import Reads, CB, HB
inp = sys.argv[2]
def job(r):
    R = k.Region(inp, r); rd = Reads(R); z = np.load(f'{k.O}/data/pattern/{inp}/{r}.npz'); V, pos = z['vec'], z['pos'].astype('f8'); at = {v.tobytes(): i for i, v in enumerate(V)}; id = np.array([at.get(v.tobytes(), -1) for v in rd.N]); K = len(V); clip = (rd.st // HB) % CB; one = (V == 1).all(1); o = []
    for t in k.TESTS:
        y = rd.y[t]; full = clip[y[:, 1]] == 0; m = full & (id[y[:, 1]] >= 0); Y = np.zeros((len(R.people), K)); np.add.at(Y, (y[m, 0], id[y[m, 1]]), y[m, 2]); a = np.bincount(y[:, 0], y[:, 2], len(R.people)); f = np.bincount(y[full, 0], y[full, 2], len(R.people)); g = np.bincount(y[m, 0], y[m, 2], len(R.people))
        if not one.any(): continue
        rho = Y[:, one].sum(1) / pos[one].sum() / 2
        for p in np.flatnonzero(R.ok):
            q = R.qsum[p].argmax(); c = V[:, R.i[q]].astype('f8') + V[:, R.j[q]]; E = rho[p] * pos * c; o.append((t, r, p, rho[p], a[p], f[p], g[p], np.stack([E, Y[p], z['gc'], z['hid'], c, V.sum(1), pos], 1).astype('f4')))
    return o
if __name__ == '__main__':
    with ProcessPoolExecutor(int(sys.argv[1])) as ex: rows = [x for v in ex.map(job, k.part('tune')) for x in v]
    for t in k.TESTS:
        q = [x for x in rows if x[0] == t]; A = np.concatenate([x[7] for x in q]); E, Y, gc, hid, c, tot, pos = A.T; print(k.DEPTH[t], 'person-regions', len(q), 'reads', int(sum(x[4] for x in q)), 'aligned over 95%', int(sum(x[5] for x in q)), 'of these with the copies of a pattern', int(sum(x[6] for x in q)), '| expected', int(E.sum()), 'observed on patterns of the true pair', int(Y[c > 0].sum()), 'observed on other patterns', int(Y[c == 0].sum()))
        def show(n, b): print('  ', n, ' '.join(f'{l}: {Y[m].sum() / max(E[m].sum(), 1):.3f} ({E[m].sum() / E.sum() * 100:.1f}%)' for l, m in b))
        ok = c > 0; show('GC', [(f'{a}-{a + 5}%', ok & (gc * 100 >= a) & (gc * 100 < a + 5)) for a in range(15, 95, 5)]); show('hidden', [('no', ok & (hid == 0)), ('part', ok & (hid > 0) & (hid < 1)), ('all', ok & (hid == 1))]); show('copies in the pair', [(f'{a}-{b - 1}', ok & (c >= a) & (c < b)) for a, b in ((1, 2), (2, 3), (3, 4), (4, 5), (5, 9), (9, 17), (17, 33), (33, 10 ** 6))]); show('places in the panel', [(f'{a}-{b - 1}', ok & (tot >= a) & (tot < b)) for a, b in ((1, 10), (10, 77), (77, 79), (79, 200), (200, 500), (500, 1000), (1000, 10 ** 7))])
        for lo, hi in ((5, 20), (20, 50), (50, 200), (200, 1000), (1000, 1e9)): m = ok & (E >= lo) & (E < hi); print('   expected', lo, hi, 'patterns', int(m.sum()), 'mean ratio', round(float((Y[m] / E[m]).mean()), 3), 'variance/expected', round(float(((Y[m] - E[m]) ** 2 / E[m]).mean()), 2), 'extra variance phi', round(float((((Y[m] - E[m]) ** 2 - E[m]) / E[m] ** 2).mean()), 4), 'median |ratio-1|', round(float(np.median(np.abs(Y[m] / E[m] - 1))), 3))
