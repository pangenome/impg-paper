# Sum of logs with more parts: masked nodes of the graph, nodes and edges apart, masked syncmers (tune regions only)
import sys, itertools
from concurrent.futures import ProcessPoolExecutor
from ev import *
D = load([r for r in REG if PART[r] == 'tune']); [d.update(np.load(f'{W}/base2/{r}.npz')) for r, d in D.items()]
def cosb(d, i, blocks, t, one=''):   # cosine over a union of blocks, {block: weight of the block}
    u, v = d['i'], d['j']; blocks = blocks if isinstance(blocks, dict) else {b: 1. for b in blocks.split('+')}
    A = sum(c * d[f'A{one}.{i}.{b}.{t}'] for b, c in blocks.items()); K = sum(c * d[f'K{one}.{i}.{b}'] for b, c in blocks.items()); s = sum(c * d[f'S{one}.{i}.{b}.{t}'] for b, c in blocks.items())
    if i == 'syng': u, v = d['u'][u], d['u'][v]
    k = np.diag(K); a = A[:, u] + A[:, v]; b = k[u] + k[v] + 2 * K[u, v]; q = np.sqrt(np.maximum(b, 0) * s[:, None]); c = np.divide(a, q, out=np.zeros_like(a), where=q > 1e-9)
    if i == 'syng' and d['none'].any(): c[:, d['none']] = c[:, ~d['none']].min(1, keepdims=True)
    return np.minimum(c, 1)
def L(c, e=1e-9): return -np.log(np.maximum(1 - c * c, e))
def V(k):
    def fn(d, t): return sum(a * L(cosb(d, i, b, t, o)) for a, i, b, o in k)
    return fn
def run1(k): o = tally(D, V(k)); return k, [o[t, 'tune'] for t in TESTS]
g = sys.argv[2]; B = [(1, g, 'nk+ek', ''), (1, 'syng', 'nk+ek', '')]; J = [B]
J += [[(1, g, b, o)] for b in ('nk', 'ek', 'nm', 'em', 'nk+ek', 'nm+em', 'nk+ek+nm+em') for o in ('', '1')] + [[(1, 'syng', b, o)] for b in ('nk', 'ek', 'nk+ek', 'nk+ek+nm+em') for o in ('', '1')]
J += [B + [(a, g, b, o)] for b in ('nk+ek+nm+em', 'nm+em', 'nm', 'em', 'nk+nm') for o in ('', '1') for a in (.03, .1, .2, .3, .5, 1)]
J += [B + [(a, 'syng', b, o)] for b in ('nk+ek+nm+em',) for o in ('', '1') for a in (.03, .1, .3, 1)]
J += [[(a, g, 'nk', ''), (b, g, 'ek', ''), (c, 'syng', 'nk', ''), (e, 'syng', 'ek', '')] for a, b, c, e in itertools.product((.5, 1), repeat=4)]
J += [B + [(a, g, b, '1')] for a in (.1, .3, 1) for b in ('nk+ek', 'nk')] + [B + [(a, 'syng', b, '1')] for a in (.1, .3, 1) for b in ('nk+ek', 'nk')]
log(f'{len(D)} tune regions, {len(J)} variants'); print(*TESTS, 'sum', 'parts', sep='\t', flush=True)
with ProcessPoolExecutor(int(sys.argv[1])) as ex:
    for k, o in ex.map(run1, J): print(*o, sum(o), ' + '.join(f'{a} L({i}:{b}{" w1" if x else ""})' for a, i, b, x in k), sep='\t', flush=True)
log('end')
