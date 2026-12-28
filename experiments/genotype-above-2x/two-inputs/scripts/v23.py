# A limit for all features with the same copies on every candidate together (capg), and an input that can be wrong as a whole (mix)
import numpy as np
F = (.45, .65, .85, 1., 1.25); LOW = (.1, .2, .3) + F; s = dict(eps=.001, r=15, w=.5, cap=8, loc=(300, 5)); g = dict(eps=.01, r=5, w=.5, cap=4); m = dict(eps=.03, r=5, w=.5, cap=4, keep='masked'); BS = (8, 12, 18, 27, 40, 60, 100, 200)
def mix(p):   # with probability p the input says nothing about the pair
    def f(s, out):
        a = s if out is None else np.where(out, -np.inf, s); t = a.max(1, keepdims=True); q = np.exp(a - t); q /= q.sum(1, keepdims=True); n = np.isfinite(a).sum(1, keepdims=True); return np.log((1 - p) * q + p / n)
    return (f'mix{p}', f)
def bound(b): return (f'bound{b}', lambda s, out: np.maximum(s, (s if out is None else np.where(out, -np.inf, s)).max(1, keepdims=True) - b))
J, C, E = [], [], []
for b in (0, *BS): J += [(f'u{b}', 'syng', dict(s, keep='uni', free=F, capg=b)), (f'r{b}', 'syng', dict(s, keep='rep', free=LOW, capg=b)), (f'g{b}', 'impgd', dict(g, capg=b)), (f'm{b}', 'impgd', dict(m, capg=b))]
def rule(c, *T): C.append(c); E.extend((len(C) - 1, t, ('slow', 1)) for t in T or (12,))
def full(a, b, x=2, y=.5): return [(1, f'u{a}'), (1, f'r{a}'), (x, f'g{b}'), (y, f'm{b}')]
rule(full(0, 0))
for b in BS: rule(full(b, b), 4, 8, 12); rule(full(0, b)); rule(full(b, 0)); rule(full(b, b, 1, .25), 4, 8); rule(full(b, b, 3, .75))
for b in BS: C.append([(1, f'u{b}'), (1, f'r{b}')]); E.append((len(C) - 1, 6, ('slow', 60, 'syng')))
one, two = [(1, 'u0'), (1, 'r0')], [(2, 'g0'), (.5, 'm0')]
for p in (1e-2, 1e-4, 1e-8, 1e-16): rule([(1, (*mix(p), one)), (1, (*mix(p), two))], 1, 2, 4, 12)
for b in (20, 50, 100, 200, 500, 1000): rule([(1, (*bound(b), one)), (1, (*bound(b), two))])
