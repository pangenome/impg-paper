"""Many scores and their sums on the tune regions. A file of variants defines J (list of single scores: name, input, options, options None = L of the cosine) and C (list of sums: [(weight, name), ...]).
Usage: grid.py PROCESSES VARIANTS.py [PART]   Out: one line per single score and per sum"""
import sys, runpy, collections
from concurrent.futures import ProcessPoolExecutor
from model import *
from explore2f import cosb, L
PT = sys.argv[3] if len(sys.argv) > 3 else 'tune'; V = runpy.run_path(sys.argv[2]); J, C = V['J'], V.get('C', []); fam = V.get('C_from', None)
D = load([r for r in REG if PART[r] == PT]); [(d.update(np.load(f'{W}/base2/{r}.npz')), d.update(np.load(f'{W}/base3/{r}.npz'))) for r, d in D.items()]; PD = person_depth(D)
def single(d, P, X, i, t, o, keep):
    if o is None or 'cos' in o: return L(cosb(d, i, (o or {}).get('cos', 'nk+ek'), t))
    if (i, keep) not in P: P[i, keep] = prep(i, d, keep)
    q = P[i, keep]
    if (i, keep, t) not in X: X[i, keep, t] = reads(q, t) if not q.empty else np.zeros((len(d['people']), 0))
    s = score(q, X[i, keep, t], depth(d, i, t, PD), o); return np.broadcast_to(s, (len(s), len(d['i'])))
def one(r):
    d = D[r]; P, X = {}, {}; o = np.zeros((len(J), 4), int); c = np.zeros((len(C), 4), int)
    for q, t in enumerate(TESTS):
        S = {}
        for k, (n, i, v) in enumerate(J): S[n] = single(d, P, X, i, t, v, (v or {}).get('keep', 'kept')); o[k, q] = right(d, pick(d, S[n])).sum()
        for k, v in enumerate(C): c[k, q] = right(d, pick(d, sum(a * S[n] for a, n in v))).sum()
    return o, c
if __name__ == '__main__':
    log(f'{len(D)} {PT} regions, {len(J)} single scores, {len(C)} sums'); T = np.zeros((len(J), 4), int); U = np.zeros((len(C), 4), int)
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        for o, c in ex.map(one, sorted(D, key=lambda r: int(r.split('_')[1]) - int(r.split('_')[2]))): T += o; U += c
    print(*TESTS, 'sum', 'rule', sep='\t')
    for (n, i, v), o in zip(J, T): print(*o, o.sum(), n, i, v, sep='\t')
    for v, o in zip(C, U): print(*o, o.sum(), ' + '.join(f'{a} {n}' for a, n in v), sep='\t')
    log('end')
