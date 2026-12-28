"""Haplotypes that are wrong in each region for some rules of a table of tune.py: where.py OUT.npz TEST RULE... (tune regions)"""
import sys, numpy as np, collections; sys.path.insert(0, '/moosefs/guarracino/impg-paper/genotype-above-2x/scripts'); import harness as h
z = np.load(sys.argv[1]); t = sys.argv[2]; R = list(z['rules']); I = [R.index(r) for r in sys.argv[3:]]; k = z['keys']; m = k[:, 0] == t; loc = h.stored(t)['locityper']; C = collections.defaultdict(lambda: np.zeros(len(I) + 1, int))
for (_, s, r), v in zip(k[m], z['inside'][m]): C[r] += np.array([*(2 - v[I]), 2 - (sum(x > 33 for x in loc[s, r][2:]) if loc[s, r] else 0)])
print('region', *sys.argv[3:], 'locityper', sep='\t'); print('sum', *sum(C.values()), sep='\t')
for r, v in sorted(C.items(), key=lambda x: -max(x[1][:-1]))[:25]: print(r, *v, sep='\t')
