#!/usr/bin/env python3
"""Second computation of the likelihood of mate pairs, with plain string search and dictionaries in python, from the graph (or the SYNG walks) and the read files, for random person-regions of the tune part. It must give the numbers of wread.py for every pair of candidates and the same call.
Usage: proof.py PROCESSES PERSON-REGIONS_PER_DEPTH INPUT...   Out: tables/proof.tsv"""
import bisect, collections, glob, gzip, itertools, math, random, re, sys, tarfile, time, numpy as np
from concurrent.futures import ProcessPoolExecutor
import ties as k, lab
from wread import Words, SWords
E, Q = .05, .5; TR = str.maketrans('ACGTacgt', 'TGCAtgca'); rc = lambda s: s.translate(TR)[::-1]; G = '/moosefs/guarracino/impg-paper/genotype-human-new'
def graph(inp, t, r, person):   # {(read, mate): [aligned length, clip, copies per candidate]}, words that all candidates hold once, words per candidate, number of aligned reads
    S, P = {}, {}
    for l in open(f'{G}/cmrg-hprc/graphs/{inp}/{r}/g.gfa'):
        c = l.rstrip('\n').split('\t')
        if c[0] == 'S': S[c[1]] = c[2]
        if c[0] == 'P': P[c[1]] = [(x[-1], x[:-1]) for x in c[2].split(',')]
    spell = lambda w: ''.join(S[n] if s in '+>' else rc(S[n]) for s, n in w); N = sorted(P); C = [spell(P[n]).upper() for n in N]; H = len(N); text = '|'.join(C); at = list(itertools.accumulate((len(c) + 1 for c in C), initial=0)); cache = {}
    def copies(w):   # places of a word on every candidate, both strands
        if w not in cache:
            v = [0] * H
            for x in {w, rc(w)}:
                i = text.find(x)
                while i >= 0: v[bisect.bisect_right(at, i) - 1] += 1; i = text.find(x, i + 1)
            cache[w] = cache[rc(w)] = v
        return cache[w]
    def walk(p):   # places of a walk on every path, both directions
        w = [(s == '>', n) for s, n in p]; b = [(not s, n) for s, n in w[::-1]]; v = []
        for n in N: q = [(s == '+', x) for s, x in P[n]]; v.append(sum(q[i:i + len(w)] in (w, b) for i in range(len(q) - len(w) + 1)))
        return v
    R = collections.OrderedDict(); d = 'graph' + ('-wfmash' if inp == 'impgw' else '')
    for l in gzip.open(f'{k.G}/feat/reads/{d}/{t}/{r}.tsv.gz', 'rt'):
        c = l.rstrip('\n').split('\t')
        if c[0] == person: R.setdefault((c[1], c[2].replace('0', '1'), int(c[4]), int(c[5]), int(c[3])), []).append((int(c[10]), c[6], int(c[7])))
    M = {}; clean = n = 0
    for (name, mate, a, b, rl), v in R.items():
        low = min(x[0] for x in v); full = b - a >= .95 * rl; u = [0] * H; seen = set()
        for e, p, s in v:
            if e > low: continue
            p = re.findall(r'([<>])(\d+)', p); q = spell(p).upper(); s = max(0, min(s, len(q) - 150)); w = q[s:s + 150]
            if full and len(w) == 150 and any(copies(w)):
                if min(w, rc(w)) not in seen: seen.add(min(w, rc(w))); u = [x + y for x, y in zip(u, copies(w))]
            else: u = [x + y for x, y in zip(u, walk(p))]
        if not any(u): continue
        n += 1; clean += full and all(x == 1 for x in u); z = 1 if full else .3
        if (name, mate) not in M or b - a > M[name, mate][0]: M[name, mate] = (b - a, z, u)
    K = [collections.Counter(min(w, rc(w)) for w in (c[i:i + 150] for i in range(len(c) - 149))) for c in C]; once = sum(all(x[w] == 1 for x in K) for w in K[0]); T = [sum(x.values()) for x in K]; return M, clean / once / 2 if once >= 300 else n / (sum(T) / H) / 2, T, n
def syng(t, r, person):
    f, = glob.glob(f"{G}/dump/pos/cmrg-hprc/{r.split('_')[0]}.*.tar.gz"); z = np.load(f'{k.G}/feat/syng/cmrg-hprc/{r}.npz'); hid = {int(x) for x, n, u in zip(z['keys'], z['isnode'], z['kept']) if n and not u}
    with tarfile.open(f) as a: P = [{int(x.split(':')[1]): int(x.split(':')[0]) for x in l.rstrip('\n').split('\t')[5].split(',')} for l in a.extractfile(f'./grch38_1_{r}.tsv').read().decode().splitlines() if l[0] == 'W']
    by = [collections.defaultdict(list) for _ in P]; [by[i][abs(s)].append(p) for i, w in enumerate(P) for p, s in w.items()]; cache = {}
    def fit(q):
        if q not in cache:
            best, v = 0, [0] * len(P)
            for i, w in enumerate(P):
                for d in (1, -1):
                    for o in {x - d * p for s, p in q for x in by[i][abs(s)]}:
                        c = sum(w.get(o + d * p) == d * s for s, p in q)
                        if c > best: best, v = c, [0] * len(P)
                        if c == best and c: v[i] += 1
            cache[q] = best, v
        return cache[q]
    M = {}; clean = n = 0
    for l in gzip.open(f'{k.G}/feat/reads/syng/{t}/{r}.tsv.gz', 'rt'):
        c = l.rstrip('\n').split('\t')
        if c[0] != person: continue
        q = [tuple(map(int, x.split(':'))) for x in c[4].split(',')]; p0 = q[0][1]; b, v = fit(tuple((s, p - p0) for s, p in q)); n += 1; w = 1 if b == len(q) else 0; clean += w == 1 and all(x == 1 for x in v); M[c[1], c[2]] = 0, w * (1j if any(abs(s) in hid and any(x[abs(s)] for x in by) for s, _ in q) else 1), v
    T = []; once = 0
    for i, w in enumerate(P):
        o = 0.; p = sorted(w)
        for s in range(p[0] - 87, p[-1] + 1):
            q = tuple((w[x], x - s) for x in p[bisect.bisect_left(p, s):bisect.bisect_right(p, s + 87)])
            if q: o += .5 if any(abs(x) in hid for x, _ in q) else 1; once += i == 0 and all(x == 1 for x in fit(tuple((x, y - q[0][1]) for x, y in q))[1])
        T.append(o)
    return M, clean / once / 2, T, n
def job(a):
    inp, t, r, p = a; t0 = time.time(); R = k.Region(inp, r); x = R.people.index(p); sy = inp == 'syng'; M, rho, T, n = syng(t, r, p) if sy else graph(inp, t, r, p); names = {q for q, _ in M}; rho *= len(names) / n; I, J = R.i, R.j; S = -Q * rho * (np.array(T)[I] + np.array(T)[J])
    ln = np.r_[0, np.log(np.arange(1, 200000))]
    for q in names:
        v = [M[q, m] for m in '12' if (q, m) in M]; u = [np.array(y[2]) for y in v]; w = min(abs(y[1]) for y in v) * (.5 if any(np.iscomplex(y[1]) and y[1] for y in v) else 1); c = np.minimum(u[0], u[-1]); one = np.maximum(u[0], u[-1]) > 0; C = c[I] + c[J]; S += w * np.where(C > 0, ln[C], np.log(E) * np.where(one[I] | one[J], 1, 2))
    W = (SWords if sy else Words)(R); g = W.G // 2; h = np.r_[np.ones(g), np.full(g, .5 if sy else 1)]; f = lambda y: np.tensordot(h, y, 1); pa = 0 if sy else .3; S1, S0, S2, S3, _ = W.sums(t, 'pairs', wc=(1, pa, pa)); L = f(S1)[x] + f(2 * S0 + S2)[x] * np.log(E) - Q * W.rho(t, 'pairs')[x] * f(W.words)
    base = R.base(t)[0][x]; D = 2 if sy else .1; c = [int(lab.lex(R, t, np.where(np.arange(len(R.people))[:, None] == x, base, R.base(t)[0]), np.tile(y, (len(R.people), 1)), D)[x]) for y in (S, L)]; m = S - L; return inp, k.DEPTH[t], r, R.H, len(names), round(float(np.ptp(m)), 4), round(float(np.abs(m).max()), 4), round(float(np.ptp(L)), 1), int(c[0] == c[1]), round(time.time() - t0)
if __name__ == '__main__':
    n, m = int(sys.argv[1]), int(sys.argv[2]); random.seed(7); P = k.part('tune'); J = []
    for i in sys.argv[3:]:
        for t in k.TESTS:
            c = [r for r in P if int(r.split('_')[2]) - int(r.split('_')[1]) < (60000 if t != 'cmrg-hprc' else 30000)]
            for r in random.sample(c, m): z = np.load(f'{k.G}/feat/{i}/{t}/{r}.npz'); J.append((i, t, r, str(random.choice(list(z['samples'])))))
    with ProcessPoolExecutor(n) as ex: v = list(ex.map(job, J))
    C = 'input depth region candidates mate_pairs range_of_the_difference largest_difference range_of_the_likelihood same_call seconds'.split()
    with open(f'{k.O}/tables/proof.tsv', 'w') as f: print(*C, sep='\t', file=f); [print(*x, sep='\t', file=f) for x in v]
    for i in sys.argv[3:]: q = [x for x in v if x[0] == i]; print(i, 'person-regions', len(q), 'mate pairs', sum(x[4] for x in q), 'largest difference of the likelihood between two pairs', max(x[5] for x in q), 'over all pairs of candidates', sum(x[3] * (x[3] + 1) // 2 for x in q), 'same call', sum(x[8] for x in q), 'seconds', sum(x[9] for x in q))
    [print(*x, sep='\t') for x in v if x[5] > .02 or not x[8]]
