# Known scale: reads expected from the features of every candidate, sum of w (x - depth * copies)^2 (tune regions only)
import sys, itertools
from concurrent.futures import ProcessPoolExecutor
from explore2f import *
D = load([r for r in REG if PART[r] == 'tune']); [(d.update(np.load(f'{W}/base2/{r}.npz')), d.update(np.load(f'{W}/base3/{r}.npz'))) for r, d in D.items()]
def rss(d, i, t, how, blocks=('nk', 'ek'), shrink=0.):   # ln of the relative residual at the known depth, how = 0 mean, 1 median, 2 trimmed mean
    u, v = d['i'], d['j']; R = S = 0
    if i == 'syng': u, v = d['u'][u], d['u'][v]
    for b in blocks:
        A, K, s = d[f'A.{i}.{b}.{t}'], d[f'K.{i}.{b}'], d[f'S.{i}.{b}.{t}'][:, None]; k = np.diag(K); a = A[:, u] + A[:, v]; q = k[u] + k[v] + 2 * K[u, v]
        l = d[f'D.{i}.{b}.{t}'][:, how][:, None] if d[f'c.{i}.{b}'] >= 20 else np.full((len(A), 1), np.nan); free = np.divide(a, q, out=np.zeros_like(a), where=q > 1e-9); l = np.where(np.isnan(l) | (l == 0), free, l) * (1 - shrink) + shrink * free
        R = R + s - 2 * l * a + l * l * q; S = S + s
    o = np.maximum(R, 1e-9) / np.maximum(S, 1e-9)
    if i == 'syng' and d['none'].any(): o[:, d['none']] = o[:, ~d['none']].max(1, keepdims=True)
    return -np.log(np.maximum(o, 1e-9))
def V(k):
    def fn(d, t): return sum(a * (L(cosb(d, i, 'nk+ek', t)) if how is None else rss(d, i, t, how, shrink=z)) for a, i, how, z in k)
    return fn
def run1(k): o = tally(D, V(k)); return k, [o[t, 'tune'] for t in TESTS]
J = [[(1, i, how, z)] for i in INP for how, z in [(None, 0), (0, 0), (1, 0), (2, 0), (2, .5), (2, .8)]]
J += [[(1, g, a, z), (1, 'syng', b, z)] for g in ('impgd', 'impgw') for a in (None, 0, 2) for b in (None, 0, 2) for z in (0, .5)]
J += [[(1, g, None, 0), (1, 'syng', None, 0), (l, i, 2, 0)] for g in ('impgd', 'impgw') for i in (g, 'syng') for l in (.1, .3, 1)] + [[(1, g, None, 0), (1, 'syng', None, 0), (l, g, 2, 0), (l, 'syng', 2, 0)] for g in ('impgd', 'impgw') for l in (.1, .3, 1)]
log(f'{len(D)} tune regions, {len(J)} variants'); print(*TESTS, 'sum', 'parts', sep='\t', flush=True)
with ProcessPoolExecutor(int(sys.argv[1])) as ex:
    for k, o in ex.map(run1, J): print(*o, sum(o), ' + '.join(f'{a} {i}:{"free scale" if x is None else ("mean", "median", "trimmed")[x]}{f" shrink {z}" if z else ""}' for a, i, x, z in k), sep='\t', flush=True)
log('end')
