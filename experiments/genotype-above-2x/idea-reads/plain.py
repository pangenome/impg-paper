"""Second, plain version of the final rule for FastGA, written without fit.cpp and units.py, to test them: python loops, places by a search of the node list in every walk of the graph, groups as sets of names.
For every region of the list and every person: the pair that the rule takes, against units.py. No truth is read in the plain part.
Usage: plain.py TEST TAG PROCESSES REGION...   (fit sd=0 edit=2, eta 0.01, alpha 0.15, kappa 0.5, phi 0.1)"""
import bisect, collections, gzip, math, os, re, sys
from concurrent.futures import ProcessPoolExecutor
G = '/moosefs/guarracino/impg-paper/genotype-above-2x'; GR = '/moosefs/guarracino/impg-paper/genotype-human-new/cmrg-hprc/graphs/impgd'
def cost(edits, gap, left, right): gap = min(gap, edits); return 2 * (edits - gap) + (4 + .5 * gap if gap else 0) + (4 + .4 * left if left > 0 else 0) + (4 + .4 * right if right > 0 else 0)
def one(a):
    t, r = a; ln, P = {}, {}
    for l in open(f'{GR}/{r}/g.gfa'):
        c = l.rstrip('\n').split('\t')
        if c[0] == 'S': ln[c[1]] = len(c[2])
        if c[0] == 'P': P[c[1]] = c[2].split(',')
    names = sorted(P); size = {n: sum(ln[x[:-1]] for x in P[n]) for n in names}; F = {}; back = {}; text = {n: ',' + ','.join(P[n]) + ',' for n in names}; flip = {'+': '-', '-': '+'}; start = {}
    for n in names:   # base where each node of a walk starts
        o = 0; start[n] = []
        for x in P[n]: start[n].append(o); o += ln[x[:-1]]
    @__import__('functools').lru_cache(None)
    def find(path):   # (candidate, base of the start of the path, forward)
        x = [b + ('+' if a == '>' else '-') for a, b in re.findall('([<>])([0-9]+)', path)]; y = [b[:-1] + flip[b[-1]] for b in x[::-1]]; tot = sum(ln[b[:-1]] for b in x); o = []
        for n in names:
            for q, fw in ((x, True), (y, False)):
                s = ',' + ','.join(q) + ','; i = text[n].find(s)
                while i >= 0: k = text[n].count(',', 0, i + 1) - 1; o.append((n, start[n][k], tot, fw)); i = text[n].find(s, i + 1)
        return o
    R = collections.defaultdict(lambda: collections.defaultdict(lambda: ({}, {}))); bases = collections.Counter()   # person, read name, mate: {(candidate, start, strand): cost}
    for l in list(gzip.open(f'{G}/feat/reads/graph/{t}/{r}.tsv.gz', 'rt'))[1:]:
        s, q, m, L, a, b, path, ps, pe, _, ed, _ = l.rstrip('\n').split('\t'); L, a, b, ps, pe, ed = map(int, (L, a, b, ps, pe, ed)); D = R[s][q][int(m) - 1]
        for n, o, tot, fw in find(path):
            x, y = (o + ps, o + pe) if fw else (o + tot - pe, o + tot - ps); k = cost(ed, abs((pe - ps) - (b - a)), min(a, x), min(L - b, size[n] - y)); z = n, x - a, y + L - b, fw
            z = next((w for w in D if w[0] == n and w[3] == fw and abs(w[1] - z[1]) <= 2), z); D[z] = min(D.get(z, 1e9), k)
    import numpy as np; z = np.load(f'{G}/feat/impgd/{t}/{r}.npz'); node = z['isnode']; one_copy = node & z['kept'] & (z['M'].min(0) == 1) & (z['M'].max(0) == 1); one_copy = one_copy if one_copy.any() else node & (z['M'].min(0) == 1) & (z['M'].max(0) == 1); w = z['length'].astype(float); out = []
    def fits(pairs):   # {candidate: fit} and cost of the best place of every pair of mates
        for A, B in pairs:
            v = {}
            if A and B:
                ba, bb = min(A.values()), min(B.values()); by = collections.defaultdict(lambda: ([], [])); [by[k[0]][0].append((k, c)) for k, c in A.items()]; [by[k[0]][1].append((k, c)) for k, c in B.items()]; top = 0
                for n in names:
                    x, y = by[n] if n in by else ([], []); g = 0
                    for (_, x0, x1, fx), cx in x:
                        for (_, y0, y1, fy), cy in y:
                            if fx != fy:
                                d = y1 - x0 if fx else x1 - y0
                                if 100 <= d <= 1000: p = math.exp(-(cx - ba) - (cy - bb)); g += p; top = max(top, p)
                    apart = math.exp(-6 + max([-4] + [-(c - ba) for _, c in x]) + max([-4] + [-(c - bb) for _, c in y])); v[n] = max(g, apart); top = max(top, apart)
                yield {n: c / top for n, c in v.items()}, ba + bb
            else:
                C = A or B; best = min(C.values()); g = collections.Counter()
                for k, c in C.items(): g[k[0]] += math.exp(-(c - best))
                yield {n: max(g[n], math.exp(-4)) for n in names}, best
    def virtual(n):   # pairs of mates of 150 bases without errors, 450 bases from end to end, one every 10 bases of the candidate
        for x in range(-300, size[n] - 149, 10):
            o = []
            for a, fw in ((x, True), (x + 300, False)):
                D = {}
                if 0 <= a and a + 150 <= size[n]:
                    k = range(bisect.bisect_right(start[n], a) - 1, bisect.bisect_left(start[n], a + 150)); path = ''.join('<>'[P[n][q][-1] == '+'] + P[n][q][:-1] for q in k); i = a - start[n][k[0]]
                    for m, u, tot, f in find(path): D[(m, u + i, u + i + 150, f == fw) if f else (m, u + tot - i - 150, u + tot - i, f == fw)] = 0
                o.append(D)
            if o[0] or o[1]: yield o
    holds = lambda v: frozenset(n for n in names if math.log(v[n]) >= math.log(.3)); E = collections.defaultdict(collections.Counter)   # group of a pair of mates: the candidates that hold its place
    for n in names:
        for v, _ in fits(virtual(n)): E[holds(v)][n] += 10
    rest = {n: size[n] - sum(E[g][n] for g in E) for n in names}; low = min(rest.values()); E['rest'] = collections.Counter({n: rest[n] - low for n in names}); S = z['M'][:, node].astype(float); nl = w[node]; H = len(names)
    share = np.array([[max((np.maximum(S[i] - S[j], 0) * nl).sum(), (np.maximum(S[j] - S[i], 0) * nl).sum()) / max(size[names[i]], size[names[j]]) for j in range(H)] for i in range(H)]); gain = np.exp(-1000 * share); L = lambda c: np.array([c[n] for n in names], float)
    for s in sorted(R):
        Q = list(fits(R[s].values())); by = collections.defaultdict(list)
        for v, c in Q: by[holds(v)].append((L(v), .01 * math.exp(.15 * min(4 * (c // 4), 20))))
        x = z['X'][list(z['samples']).index(s)].astype(float); depth = (x * w)[one_copy].sum() / w[one_copy].sum(); lam = depth / 2 / ((x * w)[node].sum() / len(Q)); F = np.zeros((H, H))
        for g in set(E) | set(by):
            n = len(by[g]) if g in by else 0; e = L(E[g]) if g in E else np.zeros(H); F += (sum((np.log(b + v[:, None] + v[None, :]) for v, b in by[g]), np.zeros((H, H))) - .5 * lam * (e[:, None] + e[None, :])) / (1 + .1 * n)
        I = sorted(((i, j) for i in range(H) for j in range(i, H)), key=lambda k: -F[k])[:400]; p = np.array([math.exp(F[k] - F[I[0]]) for k in I]); I = [k for k, q in zip(I, p) if q > 1e-4]; p = p[p > 1e-4] / p[p > 1e-4].sum()
        T = [sum(q * max(gain[i, a] + gain[j, b], gain[i, b] + gain[j, a]) for q, (a, b) in zip(p, I)) for i, j in I]; k = max(range(len(I)), key=lambda k: (round(T[k], 6), F[I[k]])); out.append((t, r, s, len(Q), tuple(names[q] for q in I[k]), T[k], F))
    return out
if __name__ == '__main__':
    t, tag, n, R = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4:]
    with ProcessPoolExecutor(n) as ex: P = [x for v in ex.map(one, [(t, r) for r in R]) for x in v]
    os.environ['NUMBA_NUM_THREADS'] = '1'; import numpy as np, units as u, grids; same = 0; gap = []; far = []; last = None; e, q = grids.RULE
    for t, r, s, nf, pair, best, F in P:
        if r != last: g = u.Reg('impgd', t, r, tag); last = r
        o = g.person(s, caps=((e, [q]),)); f = o['cap'][(*e, *q)]; k = u.risk(f, np.exp(-1000 * o['share'])); i, j = sorted(g.names.index(x) for x in pair); c = g.first(o, k); same += tuple(sorted(c)) == (i, j); gap.append(k.max() - k[i, j]); d = (f - f.max()) - (F - F.max()); m = np.triu(F > F.max() - 20); far.append(np.abs(d[m]).max()); assert nf == o['n'], (r, s, nf, o['n'])
    print(f'{t}: {len(R)} regions, {len(P)} people x regions, same pair {same}, expected right haplotypes of the plain pair under those of the pair of units.py by at most {max(gap):.4f} (over 0.05 in {sum(x > .05 for x in gap)}), scores of the pairs within 20 nats of the best differ by at most {max(far):.2f} nats, median of the largest difference {np.median(far):.3f}')
