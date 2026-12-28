# Wrong calls of a rule on tune: QV class of the called haplotypes, which term is against the best right pair, regions with most of them. Usage: err4.py PROCESSES
import sys, collections
from concurrent.futures import ProcessPoolExecutor
from model import *
D = load([r for r in REG if PART[r] == 'tune']); [(d.update(np.load(f'{W}/base3/{r}.npz'))) for r, d in D.items()]; PD = person_depth(D)
F = (.45, .65, .85, 1., 1.25); TERMS = [(1, 'syng', dict(eps=.001, r=15, w=.5, free=F, cap=8, loc=(300, 5))), (2, 'impgd', dict(eps=.01, r=5, w=.5, cap=4)), (.5, 'impgd', dict(eps=.03, r=5, w=.5, cap=4, keep='masked'))]
def one(r):
    d = D[r]; o = []
    for t in TESTS:
        S = []
        for b, i, k in TERMS: P = prep(i, d, k.get('keep', 'kept')); S.append(b * np.broadcast_to(score(P, reads(P, t) if not P.empty else np.zeros((len(d['people']), 0)), depth(d, i, t, PD), k, None, t), (len(d['people']), len(d['i']))))
        p = pick(d, sum(S)); H = d['H'].astype(int)
        for q, s in enumerate(d['people']):
            if not d['use'][q]: continue
            h1 = H[q, p[q]]; top = H[q].max(); ok = np.flatnonzero(H[q] == top); b = ok[sum(S)[q][ok].argmax()]; o.append((t, r, str(s), h1, top, *(round(float(x[q, b] - x[q, p[q]]), 2) for x in S), int((S[0][q] > S[0][q, b]).sum()), round(float(d['Q'][q, p[q]]), 1), round(float(d['Q'][q].max()), 1)))
    return o
if __name__ == '__main__':
    one(next(iter(D)))
    with ProcessPoolExecutor(int(sys.argv[1])) as ex: O = [x for o in ex.map(one, sorted(D, key=lambda r: int(r.split('_')[1]) - int(r.split('_')[2]))) for x in o]
    import csv; T = h.truth('cmrg-hprc'); sg = lambda v: '0' if abs(v) < .5 else '+' if v > 0 else '-'
    for t in TESTS:
        w = [x for x in O if x[0] == t and x[3] < x[4]]; L = h.stored(t)['locityper']; lost = sum(x[4] - x[3] for x in w); c = collections.Counter(tuple(sg(v) for v in x[5:8]) for x in w); lr = collections.Counter(); [lr.update({x[1]: x[4] - x[3]}) for x in w]
        ll = {(s, r): 0 if v is None else sum(q > 33 for q in v[2:]) for (s, r), v in L.items()}
        print(t, 'wrong person-regions', len(w), 'haplotypes lost', lost, 'not reachable', sum(2 - x[4] for x in O if x[0] == t), 'Locityper right in these', sum(ll[x[2], x[1]] >= x[4] for x in w), 'Locityper wrong where the rule is right', sum(ll[x[2], x[1]] < x[3] for x in O if x[0] == t))
        print('  sign of the right pair in SYNG, graph, masked graph (0 = within 0.5):', dict(c.most_common(12)))
        print('  QV sum of the call minus the best:', dict(sorted(collections.Counter(int((x[10] - x[9]) // 5) * 5 for x in w).items())))
        print('  regions:', [(r, n, sum(2 - ll[x[2], x[1]] for x in O if x[0] == t and x[1] == r)) for r, n in lr.most_common(15)], 'regions with a loss', len(lr))
