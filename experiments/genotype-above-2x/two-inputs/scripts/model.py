"""Log likelihood models over the features of one input.
  depth(d, inp, t, PD)          reads expected from one copy, people x (nodes, edges), from the features that every candidate holds once; the median of the person over the regions when the region has under 20
  score(P, X, lam, o, w, t)     people x pairs. o: eps = reads of a feature that the pair lacks as part of one copy, r = size of the negative binomial (0 = Poisson, nb1 = every copy adds its own), w = power of the weight ln(H/n) (0 = weight 1),
                                cap = most that one feature can take from a pair (against the number of copies that fits the feature best), capx and capm = the same apart for features with more and with fewer reads than expected,
                                free = multiples of the expected reads to try (the best one counts), loc = (window, prior): expected reads times the local depth of local.py, lw = weight of a node times its bases ** lw
  own_weight(P, d)              the weights without the person's own sequences"""
from like import *
def person_depth(D):   # median over the regions, for the regions with too few such features
    o = {}
    for i in INP:
        for b in ('nk', 'ek'):
            for t in TESTS: v = np.stack([d[f'D.{i}.{b}.{t}'][:, 2] if d[f'c.{i}.{b}'] >= 20 else np.full(len(d['people']), np.nan) for d in D.values()]); o[i, b, t] = np.nanmedian(v, 0) if np.isfinite(v).any() else None
        for t in TESTS:
            if i != 'syng': o[i, 'ek', t] = o[i, 'nk', t]
    return o
def depth(d, i, t, PD):
    n = d[f'D.{i}.nk.{t}'][:, 2] if d[f'c.{i}.nk'] >= 20 else PD[i, 'nk', t]
    e = n if i != 'syng' else d[f'D.{i}.ek.{t}'][:, 2] if d[f'c.{i}.ek'] >= 20 else PD[i, 'ek', t]
    n = np.maximum(n, .1 * PD[i, 'nk', t]); e = np.maximum(e, .1 * PD[i, 'ek', t]); return n, e
def own_weight(P, d):   # ln(H / n) without the candidates of the person, people x features
    M = np.load(f'{G}/feat/{P.inp}/cmrg-hprc/{P.r}.npz')['M'][:, P.q] > 0; names = d['syng_names'] if P.inp == 'syng' else d['names']; o = np.zeros((len(d['people']), len(P.q)))
    for q, s in enumerate(d['people']): k = np.array([not str(n).startswith(f'{s}#') for n in names]); n = M[k].sum(0); o[q] = np.where(n > 0, np.log(k.sum() / np.maximum(n, 1)), 0)
    return o
def local(P, i, t, lam, win, prior):   # people x features: reads seen on the shared features around / reads expected, pulled to 1 by prior reads
    if not hasattr(P, 'loc'): P.loc = np.load(f'{W}/local/{P.r}.npz'); P.at = np.searchsorted(P.loc[f'{i}.var'], P.q); P.oe = {}; assert (P.loc[f'{i}.var'][P.at] == P.q).all()
    if (t, win) not in P.oe: P.oe[t, win] = P.loc[f'{i}.{win}.{t}.O'][:, P.at].astype(float), P.loc[f'{i}.{win}.E'][P.at] * np.where(P.isnode, lam[0][:, None], lam[1][:, None])
    a, b = P.oe[t, win]; return (a + prior) / (b + prior)
def score(P, X, lam, o, w=None, t=None):
    if P.empty: return np.zeros((len(X), 1))
    l = np.where(P.isnode, lam[0][:, None], lam[1][:, None]); l = l * np.clip(local(P, P.inp, t, lam, *o['loc']), o.get('min', .02), o.get('max', 3)) if o.get('loc') else l; w = np.broadcast_to(P.w, X.shape) if w is None else w
    w = w ** o.get('w', 0)
    if o.get('lw'): f = np.where(P.isnode, np.maximum(P.length, 1), 1.) ** o['lw']; w = w * (f / f.mean())
    s = pairs_ll(P, X, l, w, o)
    if P.none is not None and P.none.any(): s[:, P.none] = s[:, ~P.none].min(1, keepdims=True)
    return s
