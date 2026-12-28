# Cosine over blocks of features and sums of logs (base2.py)
from ev import *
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
