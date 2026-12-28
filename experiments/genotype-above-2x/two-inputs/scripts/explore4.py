# Likelihood of one input alone (tune regions only)
import sys, itertools
from concurrent.futures import ProcessPoolExecutor
from model import *
D = load([r for r in REG if PART[r] == 'tune']); [d.update(np.load(f'{W}/base3/{r}.npz')) for r, d in D.items()]; PD = person_depth(D)
def one(a):   # one region, all variants
    r, J = a; d = D[r]; o = np.zeros((len(J), 4), int); P = {}; X = {}
    for k, (i, v) in enumerate(J):
        for q, t in enumerate(TESTS):
            if i not in P: P[i] = prep(i, d)
            if (i, t) not in X: X[i, t] = reads(P[i], t) if not P[i].empty else np.zeros((len(d['people']), 0))
            S = score(P[i], X[i, t], depth(d, i, t, PD), v); S = np.broadcast_to(S, (len(S), len(d['i']))); o[k, q] = right(d, pick(d, S)).sum()
    return o
F = (.4, .55, .7, .85, 1., 1.2, 1.5)
J = [(i, dict(eps=e, r=r, w=w)) for i in INP for e in (.01, .03, .1, .3) for r in (0, 5, 20) for w in ('1', 'idf')]
J += [(i, dict(eps=.1, r=r, len=150)) for i in ('impgd', 'impgw') for r in (0, 5, 20)] + [(i, dict(eps=e, r=r, w=w, free=F)) for i in INP for e in (.03, .1) for r in (0, 20) for w in ('1', 'idf')]
J += [(i, dict(eps=e, r=r, pi=p, low=l)) for i in INP for e in (.03, .1) for r in (0, 20) for p in (.02, .1) for l in (0, .2)]
log(f'{len(D)} tune regions, {len(J)} variants'); T = np.zeros((len(J), 4), int)
with ProcessPoolExecutor(int(sys.argv[1])) as ex:
    for o in ex.map(one, [(r, J) for r in D]): T += o
print(*TESTS, 'sum', 'input', 'model', sep='\t')
for (i, v), o in zip(J, T): print(*o, o.sum(), i, ' '.join(f'{a}={"yes" if a == "free" else b}' for a, b in v.items()), sep='\t')
log('end')
