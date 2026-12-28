"""Log likelihood of the reads for every pair of candidates and every person.
  prep(inp, d, keep, test)      features whose copies differ between candidates, grouped by equal copies on all candidates (classes), classes with 0 or 1 copy first
  reads(P, test)                people x features
  pairs_ll(P, X, l, w, o)       people x pairs, sum over the features of w x log likelihood of the copies of the pair, never more than cap under that of the best number of copies, for the multiple of the depth that fits best
Pairs are those of the common candidates (graph names, SYNG row of base.py)."""
from ev import *
from core import _ll
def prep(inp, d, keep='kept', test='cmrg-hprc'):
    z = np.load(f'{G}/feat/{inp}/{test}/{d["r"]}.npz'); M = z['M'].astype(np.int64); k = z['kept'] if keep in ('kept', 'rep', 'uni') else ~z['kept'] if keep in ('masked', 'mrep', 'muni') else np.ones(M.shape[1], bool)
    if keep[-3:] in ('rep', 'uni'): k = k & ((np.load(f'{W}/rep/{d["r"]}.npz')[inp] > .5) == (keep[-3:] == 'rep'))   # in repeats, or not (rep.py)
    q = np.flatnonzero(k & (M.min(0) != M.max(0))); n = (M > 0).sum(0)[q]; H = len(M); u = d['u'] if inp == 'syng' else np.arange(H)
    P = NS(inp=inp, r=d['r'], q=q, H=H, n=n, w=np.log(H / np.maximum(n, 1)), isnode=z['isnode'][q], length=z['length'][q].astype(float), none=d['none'] if inp == 'syng' else None, pairs=len(d['i']), empty=len(q) == 0, i=d['i'].astype(np.int64), j=d['j'].astype(np.int64))
    if P.empty: return P
    c, inv = np.unique(M[:, q], axis=1, return_inverse=True); o = np.argsort(c.max(0) > 1, kind='stable'); c = c[:, o]; back = np.empty(len(o), int); back[o] = np.arange(len(o)); inv = back[inv.ravel()]; c0 = int((c.max(0) <= 1).sum())
    P.fo = np.argsort(inv, kind='stable'); P.fp = np.searchsorted(inv[P.fo], np.arange(c.shape[1] + 1)); P.classes = c.shape[1]; c = c[u]; P.B = np.ascontiguousarray(c[:, :c0].astype(float)); P.BT = np.ascontiguousarray(P.B.T)
    v, gp, P.gi = [np.arange(3)], [0, 3], np.zeros((c.shape[1] - c0, P.pairs), np.uint16)   # numbers of copies that the pairs have, and which one every pair has, for the classes with more than one copy
    for x in range(c.shape[1] - c0): a, b = np.unique(c[P.i, c0 + x] + c[P.j, c0 + x], return_inverse=True); v.append(a); gp.append(gp[-1] + len(a)); P.gi[x] = b.ravel()
    P.gv, P.gp = np.concatenate(v).astype(float), np.array(gp); return P
def reads(P, t): return np.load(f'{G}/feat/{P.inp}/{t}/{P.r}.npz')['X'][:, P.q].astype(float)
def pairs_ll(P, X, l, w, o):
    c = o.get('cap') or np.inf; return _ll(np.ascontiguousarray(X), np.ascontiguousarray(l), np.ascontiguousarray(w), P.fo, P.fp, P.B, P.BT, P.gv, P.gp, P.gi, P.i, P.j, np.array(o.get('free', (1.,)), float), float(o['eps']), float(o.get('r', 0)), float(o.get('capx') or c), float(o.get('capm') or c), bool(o.get('nb1')), float(o.get('capg') or np.inf))
