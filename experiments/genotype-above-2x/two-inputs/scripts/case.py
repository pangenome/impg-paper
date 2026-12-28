# One wrong call of the sum in detail: features that differ between the called and the best right pair (numbers only, no sequences)
import sys, collections
from model import *
r, s, t = sys.argv[1:4]; d = load([r])[r]; [d.update(np.load(f'{W}/{b}/{r}.npz')) for b in ('base2', 'base3')]; q = [str(x) for x in d['people']].index(s)
D = {r: d}; PD = person_depth({x: dict(np.load(f'{W}/base3/{x}.npz')) | {'people': d['people']} for x in REG if PART[x] == 'tune'})
F = (.45, .65, .85, 1., 1.25); A = [('syng', dict(eps=.001, r=5, w=.5, free=F, cap=8), 1), ('impgd', dict(eps=.01, r=5, w=.5, cap=4), 2)]; S = 0; LAM = {}
for i, o, a in A: P = prep(i, d); LAM[i] = depth(d, i, t, PD); v = np.broadcast_to(a * score(P, reads(P, t), LAM[i], o), (len(d['people']), len(d['i']))); S = S + v; d['S' + i] = v
p = pick(d, S)[q]; H = d['H'][q]; ok = np.flatnonzero(H == H.max()); k = ok[S[q, ok].argmax()]; n = [str(x) for x in d['names']]; T = h.truth(t)[s, r]
print('called', n[d['i'][p]], n[d['j'][p]], 'right haplotypes', H[p], 'QV sum', d['Q'][q, p]); print('right ', n[d['i'][k]], n[d['j'][k]], 'right haplotypes', H[k], 'QV sum', d['Q'][q, k]); print('truth ', *T)
print('score called', S[q, p], 'right', S[q, k], 'syng', d['Ssyng'][q, p], d['Ssyng'][q, k], 'graph', d['Simpgd'][q, p], d['Simpgd'][q, k]); print('reads per copy', {i: [round(float(x[q]), 2) for x in LAM[i]] for i in LAM})
for i, o, a in A:
    P = prep(i, d); X = reads(P, t); l = np.where(P.isnode, LAM[i][0][q], LAM[i][1][q]); z = np.load(f'{G}/feat/{i}/{t}/{r}.npz'); M = z['M'].astype(int)[:, P.q]; u = d['u'] if i == 'syng' else np.arange(len(M)); g = [M[u[d['i'][c]]] + M[u[d['j'][c]]] for c in (p, k)]; x = X[q]; k0 = [max(o.get('free', (1,)), key=lambda f: score(P, X, LAM[i], {**o, 'free': (f,)})[q, c]) for c in (p, k)]
    gs = np.arange(0, 2 * M.max() + 1); co = []
    for h_, f in zip(g, k0): T = np.stack([nb(x, l * (f * y + o['eps']), o['r']) for y in gs]); b = np.array([T[np.unique(np.add.outer(M[:, e], M[:, e])), e].max() for e in range(len(x))]); c = nb(x, l * (f * h_ + o['eps']), o['r']); co.append(np.maximum(c - b, -o['cap']) * P.w ** o['w'])
    df = np.flatnonzero(g[0] != g[1]); dl = a * (co[1] - co[0]); print(i, 'scale called and right', k0, 'features that differ', len(df), 'sum of the difference right - called', round(dl.sum(), 1), 'for the right pair', round(dl[dl > 0].sum(), 1), 'against', round(dl[dl < 0].sum(), 1))
    for e in df[np.argsort(-abs(dl[df]))][:int(sys.argv[4])]: print('  ', i, z['keys'][P.q[e]], 'node' if P.isnode[e] else 'edge', 'len', int(P.length[e]), 'carriers', P.n[e], 'called', g[0][e], 'right', g[1][e], 'reads', round(float(x[e]), 2), 'for right', round(dl[e], 2))
z = np.load(f'{G}/feat/impgd/{t}/{r}.npz'); M = z['M'].astype(int); a, b = (M[d['i'][c]] + M[d['j'][c]] for c in (p, k)); m = np.flatnonzero((a != b) & ~z['kept']); print('masked nodes and edges of the graph that differ', len(m))
for e in m[:int(sys.argv[4])]: print('  ', z['keys'][e], 'len', z['length'][e], 'called', a[e], 'right', b[e], 'reads', round(float(z['X'][q][e]), 2))
