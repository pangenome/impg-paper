# The likelihood code against a direct sum on 13 regions, with its size and time
import sys, time
from model import *
D = load(REG[:12] + ['chr1_155184370_155194793']); [(d.update(np.load(f'{W}/base2/{r}.npz')), d.update(np.load(f'{W}/base3/{r}.npz'))) for r, d in D.items()]; PD = person_depth(D); worst = 0
for r, d in D.items():
    for i in INP:
        t0 = time.time(); P = prep(i, d); t1 = time.time()
        if P.empty: continue
        X = reads(P, 'cmrg-hprc'); lam = depth(d, i, 'cmrg-hprc', PD); M = np.load(f'{G}/feat/{i}/cmrg-hprc/{r}.npz')['M'].astype(float)[:, P.q]; u = d['u'] if i == 'syng' else np.arange(len(M)); L = np.where(P.isnode, lam[0][:, None], lam[1][:, None]); G2 = M[u[d['i']]] + M[u[d['j']]]; e = 0; tt = 0
        for o in (dict(eps=.01, r=0), dict(eps=.001, r=5, w=.5, cap=4, free=(.5, 1.)), dict(eps=.01, r=5, w=1, capx=8, capm=3)):
            t2 = time.time(); s = score(P, X, lam, o); tt += time.time() - t2; c = o.get('cap') or np.inf
            for p in (0, 17):
                best = None
                for k in o.get('free', (1.,)):
                    f = lambda g: X[p] * np.log(L[p] * (k * g + o['eps'])) - ((X[p] + o['r']) * np.log1p(L[p] * (k * g + o['eps']) / o['r']) if o['r'] else L[p] * (k * g + o['eps']))
                    top = np.full(len(P.q), -np.inf)
                    for q in range(len(G2)): top = np.maximum(top, f(G2[q]))
                    v = np.array([(P.w ** o.get('w', 0) * (top - np.minimum(top - f(g), np.where(L[p] * (k * g + o['eps']) < X[p], o.get('capx') or c, o.get('capm') or c)))).sum() for g in G2]); best = v if best is None else np.maximum(best, v)
                if P.none is not None and P.none.any(): best[P.none] = best[~P.none].min()
                e = max(e, np.abs(best - s[p]).max() / max(1, np.abs(best).max()))
        worst = max(worst, e); print(r, i, 'features', len(P.q), 'classes', P.classes, 'with 0 or 1 copy', P.B.shape[1], 'pairs', P.pairs, f'prepare {t1 - t0:.2f} s, three scores of 38 people {tt:.2f} s, largest relative difference {e:.1e}', flush=True)
print('largest', worst, 'PASS' if worst < 1e-9 else 'FAIL')
