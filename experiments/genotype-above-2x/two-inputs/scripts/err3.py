# Per region of tune: haplotypes lost by the stored programs and by the likelihood sums, and which part of the sum is against the right pair
import sys, collections
from model import *
from explore2f import cosb, L
D = load([r for r in REG if PART[r] == 'tune']); [(d.update(np.load(f'{W}/base2/{r}.npz')), d.update(np.load(f'{W}/base3/{r}.npz'))) for r, d in D.items()]; PD = person_depth(D)
t = sys.argv[1]; F = (.45, .65, .85, 1., 1.25); A = [('syng', dict(eps=.001, r=5, w=.5, free=F), 1), ('impgd', dict(eps=.01, r=5, w=.5), 2)]; ST = h.stored(t); lost = {p: collections.Counter() for p in (*h.PROG, 'LLsyng', 'LLgraph', 'sum')}; C = collections.Counter(); Q = []
for p in h.PROG:
    for (s, r), v in ST[p].items():
        if r in D: lost[p][r] += 2 - (0 if v is None else (v[2] > 33) + (v[3] > 33))
for r, d in D.items():
    S = []
    for i, o, a in A: P = prep(i, d); S.append(np.broadcast_to(a * score(P, reads(P, t) if not P.empty else np.zeros((38, 0)), depth(d, i, t, PD), o), (38, len(d['i']))))
    for n, s in zip(('LLsyng', 'LLgraph', 'sum'), (*S, S[0] + S[1])): q = right(d, pick(d, s)); lost[n][r] = 2 * len(q) - int(q.sum())
    s = S[0] + S[1]; p = pick(d, s)
    for q in np.flatnonzero(d['use']):
        H = d['H'][q]; b = H.max(); C['best in the panel'] += int(b)
        if H[p[q]] == b: continue
        ok = np.flatnonzero(H == b); k = ok[s[q, ok].argmax()]; x, y = S[1][q, k] - S[1][q, p[q]], S[0][q, k] - S[0][q, p[q]]; z = lambda v: '+' if v > 1e-6 else '-' if v < -1e-6 else '='; C[f'graph {z(x)} syng {z(y)}'] += 1; Q.append((r, str(d['people'][q]), int(b - H[p[q]]), round(x, 1), round(y, 1), int((s[q] > s[q, k]).sum())))
print(dict(C)); print('region', 'length', *lost, sep='\t')
for r in sorted(D, key=lambda r: -lost['sum'][r])[:40]: print(r, int(r.split('_')[2]) - int(r.split('_')[1]), *(lost[p][r] for p in lost), sep='\t')
print('all', '', *(sum(c.values()) for c in lost.values()), sep='\t')
for x in sorted(Q)[:120]: print(*x, sep='\t')
