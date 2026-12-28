#!/usr/bin/env python3
"""Reads on the nodes against the reads that the true pair predicts (tune regions, truth used only to look): share of the expected coverage by GC content, by GRCh38 or not, by mask, by copies.
Usage: diag1.py INPUT TEST PROCESSES"""
import sys, collections, numpy as np, ev
from concurrent.futures import ProcessPoolExecutor
inp, test = sys.argv[1], sys.argv[2]
def one(r):
    R = ev.load(inp, test, r); g = np.load(f'{ev.D}/cache/gfa/{inp}/{r}.npz'); n = R.isnode; M = R.M[:, n].astype(float); X = R.X[:, n]; L = R.length[n].astype(float); k = R.kept[n]; core = k & (M.min(0) == 1) & (M.max(0) == 1); ln = core & (L >= 100)
    lam = (X[:, core] * L[core]).sum(1) / L[core].sum() / 2 if core.any() else np.full(len(X), np.nan); out = []
    for s, (a, b) in enumerate(R.truth): i, j = R.q[:, a].argmax(), R.q[:, b].argmax(); out.append((R.samples[s], lam[s], M[i] + M[j], X[s]))
    return r, L, k, core, g['gc400'], g['ref'], g['low'], M.max(0), out
if __name__ == '__main__':
    P = ev.harness.part(test)
    with ProcessPoolExecutor(int(sys.argv[3])) as ex: D = list(ex.map(one, [r for r in P if P[r] == 'tune'], chunksize=1))
    per = collections.defaultdict(list); [per[s].append(l) for d in D for s, l, *_ in d[-1] if l == l]; lam = {s: np.median(v) for s, v in per.items()}
    print('depth of one haplotype, median of the regions, over the people: min, median, max', *np.round(np.percentile(list(lam.values()), [0, 50, 100]), 2)); rr = np.array([l / lam[s] for d in D for s, l, *_ in d[-1] if l == l]); print('region depth / person depth: percentiles 1 5 25 50 75 95 99', *np.round(np.percentile(rr, [1, 5, 25, 50, 75, 95, 99]), 3))
    B = collections.defaultdict(lambda: np.zeros(3))
    for r, L, k, core, gc, ref, low, mx, o in D:
        gb = np.minimum((gc * 20).astype(int) * 5, 85)
        for s, l, c, x in o:
            e = lam[s] * c * L; y = x * L; z = c > 0
            for name, lab, sel in [(('core nodes, GC', int(b)), None, core & (gb == b)) for b in np.unique(gb)] + [(('all nodes of the true pair, GC', int(b)), None, z & (gb == b)) for b in np.unique(gb)] + [(('not on GRCh38, GC', int(b)), None, z & (gb == b) & (ref == 0)) for b in np.unique(gb)] + [(('used, on GRCh38, not core', ''), None, z & k & (ref > 0) & ~core), (('used, not on GRCh38', ''), None, z & k & (ref == 0)), (('masked, on GRCh38', ''), None, z & ~k & (ref > 0)), (('masked, not on GRCh38', ''), None, z & ~k & (ref == 0))] + [(('copies in the pair, used', q), None, k & (c == q)) for q in range(1, 7)] + [(('copies in the pair, masked', q), None, ~k & (c == q)) for q in range(1, 7)] + [(('not on GRCh38, length', q), None, z & (ref == 0) & (L >= a) & (L < b)) for q, a, b in (('1', 1, 2), ('2-9', 2, 10), ('10-49', 10, 50), ('50-199', 50, 200), ('200-999', 200, 1000), ('1000+', 1000, 10**9))]:
                B[name] += (y[sel].sum(), e[sel].sum(), L[sel].sum())
            B['nodes that the true pair lacks, coverage in units of one haplotype', ''] += (y[~z].sum(), lam[s] * L[~z].sum(), L[~z].sum())
    print('class', 'bin', 'observed/expected', 'bases x people', sep='\t'); [print(a, b, f'{v[0] / max(v[1], 1e-9):.3f}', int(v[2]), sep='\t') for (a, b), v in sorted(B.items(), key=lambda q: (q[0][0], str(q[0][1]).zfill(3)))]
