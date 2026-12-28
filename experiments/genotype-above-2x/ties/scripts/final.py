#!/usr/bin/env python3
"""The three fixed rules, their calls and their counts.
  mate-pairs        near ties by the likelihood of the mate pairs: among the pairs of candidates with a cosine of at least the highest - 0.1 (SYNG: among all pairs) the pair with the highest
                    L = sum over mate pairs that the candidates hold of w ln(copies) + ln(E) sum of w x (mates that no candidate holds) - Q x rho x words, E = 0.05, Q = 0.5
                    w = 1, for the graphs 0.3 when a mate is aligned over less than 95%, for SYNG 0 when a syncmer of a mate does not fit and 0.5 when a mate (or word) touches a syncmer that the panel has elsewhere
  mate-pairs-ties   the same L, only among pairs with the same cosine (1e-10)
  hidden-edges      counts only (graphs): cosine with hidden nodes 0 and hidden edges x complexity^8 (the smaller of its two nodes), then among the pairs within 0.003 the highest cosine of the hidden edges alone
Usage: final.py PROCESSES tune|hold in|out INPUT...   in: writes calls/parts/RULE.INPUT.PART.tsv.gz (check.py joins them) and counts them with harness.score, out: people without their own two sequences"""
import collections, gzip, sys, time, numpy as np
from concurrent.futures import ProcessPoolExecutor
import ties as k, lab
from v9 import ends, weights
from wread import Words, SWords
E, Q = .05, .5
def likelihood(R, W, t):   # people x pairs of candidates
    sy = R.inp == 'syng'; g = W.G // 2; h = np.r_[np.ones(g), np.full(g, .5 if sy else 1)]; f = lambda a: np.tensordot(h, a, 1); p = 0 if sy else .3; S1, S0, S2, S3, n = W.sums(t, 'pairs', wc=(1, p, p)); return f(S1) + f(2 * S0 + S2) * np.log(E) - Q * W.rho(t, 'pairs')[:, None] * f(W.words)[None]
def rules(R):   # yields test, rule, call and score of every person
    sy = R.inp == 'syng'; W = (SWords if sy else Words)(R)
    if not sy: R.ends = ends(R); nn = R.ends[0]; cx = np.load(f'{k.O}/data/complexity/{R.inp}/{R.r}.npy').astype('f8'); u = weights(R, cx ** 8); u[:nn][~R.kept[:nn]] = 0; al = R.car > 0
    at = lambda S, c: S[np.arange(len(c)), c]
    for t in k.TESTS:
        base = R.base(t)[0]; c = R.pick(base, R.prior(t)); yield t, 'impg today', c, at(base, c); L = likelihood(R, W, t); c = lab.lex(R, t, base, L, 2 if sy else .1); yield t, 'mate-pairs', c, at(L, c); c = lab.lex(R, t, base, L); yield t, 'mate-pairs-ties', c, at(L, c)
        if not sy: S = R.cos(t, al & (u > 0), R.w * u, key='soft')[0]; c = lab.lex(R, t, S, R.cos(t, al & ~R.kept & ~R.isnode, key='he')[0], .003); yield t, 'hidden-edges', c, at(S, c)
def job(a):
    inp, r, out = a; R = k.Region(inp, r, out=out); o, calls = [], []; best = np.where(R.allow, np.maximum(R.hiA, R.hiB), 0).max(1) if out else np.maximum(R.hiA, R.hiB).max(1); old = {}
    for t, n, c, s in rules(R):
        new = R.high(t, c); old[t] = new if n == 'impg today' else old[t]; g = R.ok; o += [(inp, n, t, r, R.people[p], int(new[p]), int(old[t][p]), int(best[p])) for p in np.flatnonzero(g)]
        if not out: calls += [(n, t, R.people[p], r, R.names[R.i[x]], R.names[R.j[x]], round(float(y), 6)) for p, (x, y) in enumerate(zip(c, s))]
    return o, calls
if __name__ == '__main__':
    n, part, mode, I = int(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4:]; P = k.part(part); t0 = time.time(); D = k.DEPTH; T = open(f'{k.O}/tables/final.{part}.{mode}.tsv', 'w'); print('input', 'rule', '1X', '2X', '5X', '30X', *(f'rep/spo {d}' for d in D.values()), sep='\t', file=T); ref = {}
    if mode == 'in':
        for p in k.h.PROG: q = [k.h.count({z: v and v[2:] for z, v in k.h.stored(t)[p].items()}, set(P)) for t in k.TESTS]; ref[p] = [x['high'] for x in q]; print('stored calls', p, *ref[p], *['-'] * 4, sep='\t', file=T); print('stored calls', p, 'haplotypes', [x['n'] for x in q], 'high', ref[p], flush=True)
    H = open(f'{k.O}/tables/final.{part}.{mode}.person-regions.tsv', 'w'); print('input', 'rule', 'test', 'region', 'person', 'right', 'right_today', 'best_possible', sep='\t', file=H)
    for i in I:
        with ProcessPoolExecutor(n) as ex: v = list(ex.map(job, [(i, r, mode == 'out') for r in P]))
        rows = [x for a, _ in v for x in a]; calls = [x for _, b in v for x in b]; print(*('\t'.join(map(str, x)) for x in rows), sep='\n', file=H); names = list(dict.fromkeys(x[1] for x in rows))
        for m in names:
            q = {t: [x for x in rows if x[1] == m and x[2] == t] for t in k.TESTS}; s = [sum(x[5] for x in q[t]) for t in k.TESTS]; print(i, m, *s, *(f'{sum(x[5] > x[6] for x in q[t])}/{sum(x[5] < x[6] for x in q[t])}' for t in k.TESTS), sep='\t', file=T); line = ''
            if mode == 'in':
                C = [x for x in calls if x[0] == m]; w = []
                with gzip.open(f"{k.O}/calls/parts/{m.replace(' ', '-')}.{i}.{part}.tsv.gz", 'wt') as f: print('test', 'sample', 'region', 'name_1', 'name_2', 'score', sep='\t', file=f); [print(*x[1:], sep='\t', file=f) for x in C]
                for t in k.TESTS: z = k.h.count(k.h.score(t, {(x[2], x[3]): (x[4], x[5]) for x in C if x[1] == t})); w.append((z['high'], z['own']))
                line = f'harness.score {[a for a, _ in w]} without a COSIGT sequence {[b for _, b in w]}'
            print(i, m, 'person-regions', [len(q[t]) for t in k.TESTS], 'high', s, line, flush=True)
        print(i, 'best pair of the panel', *(sum(x[7] for x in rows if x[1] == names[0] and x[2] == t) for t in k.TESTS), *['-'] * 4, sep='\t', file=T)
    print(part, mode, 'regions', len(P), 'seconds', round(time.time() - t0))
