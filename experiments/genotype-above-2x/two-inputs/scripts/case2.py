# What decides against the right pair in some regions: loss of the right pair minus loss of the called pair, by kind of feature, with reads seen / expected for the right pair. Usage: case2.py TEST REGION...
import sys, collections
from model import *
D = load([r for r in REG if PART[r] == 'tune']); [(d.update(np.load(f'{W}/base3/{r}.npz'))) for r, d in D.items()]; PD = person_depth(D); t = sys.argv[1]
F = (.45, .65, .85, 1., 1.25); TERMS = [(1, 'syng', dict(eps=.001, r=15, w=.5, free=F, cap=8, loc=(300, 5), keep='uni')), (1, 'syng', dict(eps=.001, r=15, w=.5, free=(.1, .2, .3) + F, cap=8, loc=(300, 5), keep='rep')), (2, 'impgd', dict(eps=.01, r=5, w=.5, cap=4)), (.5, 'impgd', dict(eps=.03, r=5, w=.5, cap=4, keep='masked'))]
def close(d):
    z = np.load(f'{G}/feat/impgd/cmrg-hprc/{d["r"]}.npz'); s = z['isnode']; B = z['M'][:, s].astype(np.float32) * z['length'][s].astype(np.float32); n = B.sum(1); e = (np.array([np.abs(B - b).sum(1) for b in B]) + np.abs(n[:, None] - n)) / 2 / np.maximum(n[:, None], n); c = (1 / (1 + e / 10 ** -3.3)).astype(np.float32); i, j = d['i'], d['j']; return np.maximum(c[i][:, i] + c[j][:, j], c[i][:, j] + c[j][:, i])
def expected(s, R, T): p = np.exp((s - s.max(1, keepdims=True)) / T); p /= p.sum(1, keepdims=True); e = p.astype(np.float32) @ R; return np.where(e >= e.max(1, keepdims=True) - 1e-5, s, -np.inf)
def losses(P, X, l, w, o, g, q, k):   # loss of every feature for a pair with copies g, person q, depth multiple k
    f = lambda g: X[q] * np.log(np.maximum(l[q] * (k * g + o['eps']), 1e-300)) - (X[q] + o['r']) * np.log1p(l[q] * (k * g + o['eps']) / o['r'])
    top = np.max([f(np.full(len(P.q), float(c))) for c in range(int(P.top) + 1)], 0); return w * np.minimum(top - f(g), o['cap']), w * np.maximum(top - o['cap'], top * 0 + top - 0) * 0 + w * top
for r in sys.argv[2:]:
    d = D[r]; H = d['H'].astype(int); Ps = [prep(i, d, k.get('keep', 'kept')) for _, i, k in TERMS]; S = [b * np.broadcast_to(score(P, reads(P, t) if not P.empty else np.zeros((len(d['people']), 0)), depth(d, i, t, PD), k, None, t), (len(d['people']), len(d['i']))) for (b, i, k), P in zip(TERMS, Ps)]; A = sum(S); p = pick(d, expected(A, close(d), 12)); C = collections.defaultdict(lambda: np.zeros(4)); bad = 0; ks = collections.Counter()
    for q in range(len(p)):
        if not d['use'][q] or H[q, p[q]] == H[q].max(): continue
        bad += 1; ok = np.flatnonzero(H[q] == H[q].max()); b = ok[A[q][ok].argmax()]
        for (c, i, k), P in zip(TERMS, Ps):
            if P.empty: continue
            M = np.load(f'{G}/feat/{i}/cmrg-hprc/{r}.npz')['M'].astype(float)[:, P.q]; u = d['u'] if i == 'syng' else np.arange(len(M)); P.top = 2 * M.max(); g1, g2 = (M[u[d['i'][x]]] + M[u[d['j'][x]]] for x in (b, p[q])); lam = depth(d, i, t, PD); X = reads(P, t)
            l = np.where(P.isnode, lam[0][:, None], lam[1][:, None]); l = l * np.clip(local(P, i, t, lam, *k['loc']), .02, 3) if k.get('loc') else l; w = P.w ** k['w']; best = []
            for g in (g1, g2): v = [(-losses(P, X, l, w, k, g, q, m)[0].sum() + losses(P, X, l, w, k, g, q, m)[1].sum(), m) for m in k.get('free', (1.,))]; best.append(max(v))
            ks[i, k.get('keep', 'kept'), best[0][1], best[1][1]] += 1; a1, a2 = losses(P, X, l, w, k, g1, q, best[0][1])[0], losses(P, X, l, w, k, g2, q, best[1][1])[0]; many = M.max(0) > 1; dif = g1 != g2
            for n, z in (('one copy at most', ~many), ('more copies', many)):
                for m, y in (('right more', g1 > g2), ('right fewer', g1 < g2)): e = z & y; C[f"{i} {k.get('keep', 'kept')} | {n} | {m}"] += [e.sum(), c * (a1[e] - a2[e]).sum(), X[q][e].sum(), (l[q][e] * (best[0][1] * g1[e] + k['eps'])).sum()]
    ST = h.stored(t); lo = {u: sum(sum(x > 33 for x in (ST[u][str(a), r] or (0, 0, 0, 0))[2:]) for a, y in zip(d['people'], d['use']) if y) for u in ('fastga', 'syng', 'locityper')}; print(f'{r} {t}: rule {int(right(d, p).sum())}, present {lo}, of {2 * d["use"].sum()} haplotypes, wrong {bad}, multiples of the depth (right, called) {dict(ks)}'); [v[0] and print(f'   {k}: features {v[0] / bad:.0f}, loss of the right pair more than of the call {v[1] / bad:.1f}, reads {v[2] / bad:.0f}, expected for the right pair {v[3] / bad:.0f}, ratio {v[2] / max(v[3], 1e-9):.2f}') for k, v in sorted(C.items())]
