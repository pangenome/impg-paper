# Right haplotypes of the stored programs per part and depth
from common import *
P = h.part('cmrg-hprc'); print('program', 'part', *DEP, 'haplotypes', sep='\t')
for p in h.PROG:
    for q in ('tune', 'hold', 'all'):
        R = {r for r in P if q in ('all', P[r])}; c = [h.count({k: v and v[2:] for k, v in h.stored(t)[p].items()}, R) for t in DEP]; print(p, q, *(x['high'] for x in c), c[0]['n'], sep='\t')
