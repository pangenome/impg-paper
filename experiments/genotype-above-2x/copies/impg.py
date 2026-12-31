"""Right and very wrong haplotypes of impg with kappa 0.75 (k75) against 0.5 (try), per region, interval over regions. impg.py INPUT, INPUT = impgd (FastGA graphs) or impgw (wfmash graphs)"""
import glob, os, sys, collections, random
sys.path.insert(0, '/moosefs/guarracino/impg-paper/genotype-above-2x/scripts'); import harness as H
from concurrent.futures import ThreadPoolExecutor
inp = sys.argv[1]; T = '/moosefs/guarracino/tmp/impg-paper/pairs/out'
G = {'PDPK1': 'chr16_2532529_2682668', 'CYP2D6': 'chr22_42122284_42152960', 'C1QTNF3': 'chr5_33974170_34186479', 'GOLGA6L4': 'chr15_84069272_84428216'}
hi = lambda q: sum(x > 33 for x in q) if q else 0
lo = lambda q: sum(x <= 17 for x in q) if q else 2
def read(f):
    r = [l.rstrip('\n').split('\t') for l in open(f) if l[0] != '#'][0]; return (f.split('/')[-1][:-4], f.split('/')[-2]), tuple(r[9].split(',')) if r[13] == 'PASS' else None
U = collections.defaultdict(lambda: [0, 0]); tot = [0] * 5
for t in 'cmrg-1X cmrg-2X cmrg-5X cmrg-hprc cmrg-hgsvc cmrg-new sv-hprc sv-hgsvc sv-new'.split():
    q = []
    for o in ('k75', 'try'):
        with ThreadPoolExecutor(32) as ex: q.append(H.score(t, dict(ex.map(read, [f for f in glob.glob(f'{T}/{o}.{inp}.{t}/chr*/*.tsv') if os.path.exists(f[:-3] + 'ok')]))))
    S = H.stored(t); assert set(q[0]) == set(q[1])
    for k in q[0]:
        a, b = q[0][k], q[1][k]; v = [hi(a), hi(b), lo(a), lo(b), 2]; tot = [x + y for x, y in zip(tot, v)]; U[k[1]][0] += v[0] - v[1]; U[k[1]][1] += v[2] - v[3]
    for g, r in G.items():
        K = [k for k in q[0] if k[1] == r]
        if K: print(inp, t, g, 'n', 2 * len(K), 'k75', sum(hi(q[0][k]) for k in K), 'k50', sum(hi(q[1][k]) for k in K), *(f'{p} {sum(hi((S[p][k][2], S[p][k][3])) if S[p].get(k) else 0 for k in K)}' for p in ('cosigt', 'locityper')), flush=True)
print(inp, 'right k75 k50, very wrong k75 k50, n', *tot)
L = list(U.values()); random.seed(1); B = [[sum(x) for x in zip(*random.choices(L, k=len(L)))] for _ in range(10000)]
for i, n in enumerate(('right', 'very wrong')): b = sorted(x[i] for x in B); print(inp, n, sum(x[i] for x in L), 'interval', b[249], b[9749])
print(inp, 'regions', len(L), 'up', sum(x[0] > 0 for x in L), 'down', sum(x[0] < 0 for x in L)); print('down most', sorted((x[0], r) for r, x in U.items())[:5])
