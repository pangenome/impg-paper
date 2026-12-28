"""Many scores and their sums on one part of the regions. A file of variants defines J (single scores: name, input, options, options None = L of the cosine) and C (sums: [(weight, name), ...], a weight can be (label, function of the region)), E (decision by expected right haplotypes: [(row of C, temperature, hard, soft or slow), ...]).
Two tests at each depth: every candidate (person in the panel) and without the two sequences of the person (a stand-in for people who are not in the panel).
Usage: grid2.py PROCESSES VARIANTS.py [PART]   Out: per rule the right haplotypes at 1X 2X 5X 30X, the same without the own sequences, and there the person-regions with 0.8 of the QV of the best pair left"""
import sys, runpy, collections
from concurrent.futures import ProcessPoolExecutor
from model import *
from explore2f import cosb, L
PT = sys.argv[3] if len(sys.argv) > 3 else 'tune'; V = runpy.run_path(sys.argv[2]); J, C, X_ = V['J'], V.get('C', []), V.get('E', [])
D = load([r for r in REG if PART[r] == PT or PT == 'all']); [(d.update(np.load(f'{W}/base2/{r}.npz')), d.update(np.load(f'{W}/base3/{r}.npz'))) for r, d in D.items()]; PD = person_depth(D)
def vector(d, t, terms, scale):   # one cosine over the features of several inputs, reads divided by the reads of one copy, c = weight of an input (scale: divided by the mean length of the vector of one candidate)
    A = K = S = 0; u, v = d['i'], d['j']
    for i, c in terms:
        r = d['u'] if i == 'syng' else np.arange(len(d['names'])); c = c / np.mean(np.diag(d[f'K.{i}.nk'] + d[f'K.{i}.ek'])[r]) if scale else c
        for b, l in zip(('nk', 'ek'), depth(d, i, t, PD)): A = A + c * d[f'A.{i}.{b}.{t}'][:, r] / l[:, None]; K = K + c * d[f'K.{i}.{b}'][np.ix_(r, r)]; S = S + c * d[f'S.{i}.{b}.{t}'] / l ** 2
    k = np.diag(K); q = np.sqrt(np.maximum(k[u] + k[v] + 2 * K[u, v], 0) * S[:, None]); a = A[:, u] + A[:, v]; c = np.minimum(np.divide(a, q, out=np.zeros_like(a), where=q > 1e-9), 1)
    if d['none'].any(): c[:, d['none']] = c[:, ~d['none']].min(1, keepdims=True)
    return L(c)
def single(d, P, X, w, i, t, o, own):
    o = o or {'cos': 'nk+ek'}; keep = o.get('keep', 'kept')
    if 'vec' in o: return vector(d, t, o['vec'], o.get('scale'))
    if 'form' in o: c = cosb(d, i, 'nk+ek', t); return {'cosine': lambda: c, 'log': lambda: np.log(np.maximum(c, 1e-9)), 'standard': lambda: (c - c.mean(1, keepdims=True)) / np.maximum(c.std(1, keepdims=True), 1e-12), 'rank': lambda: -np.argsort(np.argsort(-c, 1), 1).astype(float)}[o['form']]()
    if 'ties' in o:   # among the pairs within a distance of the best of this input the other one decides
        c = cosb(d, i, 'nk+ek', t); s = cosb(d, o['ties'][0], 'nk+ek', t); ok = ~(OUT[d['r']] if own else np.zeros(c.shape, bool)); return np.where(np.where(ok, c, -9).max(1, keepdims=True) - c <= o['ties'][1], s, -9.)
    if 'cos' in o: return L(cosb(d, i, o['cos'], t))   # weights with the own sequences, a feature that only they hold does not change the order of the other pairs
    if (i, keep) not in P: P[i, keep] = prep(i, d, keep); P[i, keep].own = None if P[i, keep].empty else own_weight(P[i, keep], d)
    q = P[i, keep]
    if (i, keep, t) not in X: X[i, keep, t] = reads(q, t) if not q.empty else np.zeros((len(d['people']), 0))
    s = score(q, X[i, keep, t], depth(d, i, t, PD), o, q.own if own else None, t); return np.broadcast_to(s, (len(s), len(d['i'])))
def close(d, kind):   # pairs x pairs: closeness of a called pair to every pair that could be true, from the bases that differ between two candidates on the graph (all nodes). kind = (form, e0, graph): e = differing bases / bases, e0 = 1 means an error rate of 10^-3.3 (QV 33)
    z = np.load(f'{G}/feat/{kind[2] if len(kind) > 2 else "impgd"}/cmrg-hprc/{d["r"]}.npz'); s = z['isnode']; B = z['M'][:, s].astype(np.float32) * (z['length'][s].astype(np.float32) if kind[2:] != ('syng',) else np.float32(28)); B = B[d['u']] if kind[2:] == ('syng',) else B; n = B.sum(1); D_ = np.array([np.abs(B - b).sum(1) for b in B]); e = (D_ + np.abs(n[:, None] - n)) / 2 / np.maximum(n[:, None], n); f, a = kind[:2]; a = a * 10 ** -3.3
    c = {'hard': lambda: e < a, 'soft': lambda: 1 / (1 + (e / a) ** 2), 'slow': lambda: 1 / (1 + e / a), 'root': lambda: 1 / np.sqrt(1 + e / a), 'qv': lambda: -np.log10(e + a) / 4, 'exp': lambda: np.exp(-e / a)}[f]().astype(np.float32); i, j = d['i'], d['j']; return np.maximum(c[i][:, i] + c[j][:, j], c[i][:, j] + c[j][:, i])
def expected(s, R, T):   # the pair with the highest expected closeness to the true pair, equal ones by the score
    p = np.exp((s - s.max(1, keepdims=True)) / T); p /= p.sum(1, keepdims=True); e = np.where(np.isfinite(s), p.astype(np.float32) @ R, -1); return np.where(e >= e.max(1, keepdims=True) - 1e-5, s, -np.inf)
def add(d, S, f, out): return sum((a[1](d) if isinstance(a, tuple) else a) * (S[n] if isinstance(n, str) else n[1](add(d, S, n[2], out), out)) for a, n in f)
OUT = {}; ST = {t: h.stored(t) for t in TESTS}
def one(r):
    d = D[r]; P, X = {}, {}; O = np.zeros((len(J) + len(C) + len(X_), 28), int); KS = {k: close(d, k) for k in {k for _, _, k in X_}}; me = np.array([[str(n).startswith(f'{s}#') for n in d['names']] for s in d['people']]); out = me[:, d['i']] | me[:, d['j']]; OUT[r] = out
    Q = np.where(out, -1, d['Q']); H = np.where(out, 0, np.where(d['H'] == 255, 0, d['H'])); qb = Q.max(1); use = d['use']; ix = np.arange(len(use)); best = np.array([use.sum() * 0, 0]); top = (H.max(1)[use]).sum()
    for q, t in enumerate(TESTS):
        old = [np.array([sum(x > 33 for x in (ST[t][a][str(s), r] or (0, 0, 0, 0))[2:]) for s in d['people'][use]]) for a in ('fastga', 'syng')]   # right haplotypes of the stored calls
        for own in (0, 1):
            S = {n: single(d, P, X, None, i, t, v, own) for n, i, v in J}
            for k, f in enumerate([*([(1, n)] for n, _, _ in J), *C]):
                s = add(d, S, f, out if own else None); s = np.where(out, -np.inf, s) if own else s
                for k, s in [(k, s)] + [(len(J) + len(C) + y, expected(s, KS[kind], T)) for y, (c, T, kind) in enumerate(X_) if k == len(J) + c]:   # a rule of C, and the decisions of E on it
                    p = pick(d, s)
                    if not own:
                        a = right(d, p).astype(int); O[k, q] = a.sum()
                        for y, b in enumerate(old): O[k, 12 + 8 * y + q] = (a > b).sum(); O[k, 16 + 8 * y + q] = (a < b).sum()
                    else: O[k, 4 + q] = H[ix, p][use].sum(); O[k, 8 + q] = (np.round(Q[ix, p][use] / np.maximum(qb[use], 1e-9), 2) > .8).sum()
    return O, top, use.sum()
def label(c): return ' + '.join(f'{a[0] if isinstance(a, tuple) else a} {n if isinstance(n, str) else n[0] + "(" + label(n[2]) + ")"}' for a, n in c)
LAB = [*(n for n, _, _ in J), *map(label, C)]; LAB += [f'expected {k} T={T} of ({LAB[len(J) + c]})' for c, T, k in X_]
if __name__ == '__main__':
    r0 = next(iter(D)); one(r0)   # compiles before the fork
    log(f'{len(D)} {PT} regions, {len(J)} single scores, {len(C)} sums'); T = 0; top = n = 0
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        rs = sorted(D, key=lambda r: int(r.split('_')[1]) - int(r.split('_')[2])); R = []
        for o, a, b in ex.map(one, rs): T = T + o; top += a; n += b; R.append(o)
    np.savez_compressed(f"{W}/grid/{os.path.basename(sys.argv[2])[:-3]}.{PT}.npz", regions=rs, rules=LAB, right=np.array(R))   # regions x rules x 28: 12 columns of the table, then person-regions repaired and spoiled beside the stored calls on FastGA and on SYNG (4 depths each)
    print(f'person-regions {n}, haplotypes {2 * n}, right haplotypes of the best pair left without the own sequences {top}'); K = ('1X', '2X', '5X', '30X'); print(*K, 'sum', *(f'out.{k}' for k in K), 'out.sum', *(f'out8.{k}' for k in K), 'rule', sep='\t')
    for f, o in zip(LAB, T): print(*o[:4], o[:4].sum(), *o[4:8], o[4:8].sum(), *o[8:12], f, sep='\t')
    for n, i, v in J: print('#', n, i, v)
    log('end')
