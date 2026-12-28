#!/usr/bin/env python3
"""Second, slow and plain computation of the likelihood of depth.py (rule points) from the read files and the graph (SYNG: from the read files and the counts of impg), without the caches, for some regions, people and pairs. Prints the largest difference.
Usage: slow.py INPUT TEST PEOPLE REGION..."""
import collections, csv, gzip, math, random, sys, numpy as np, depth
inp, test, np_, regions = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4:]; G = depth.G; random.seed(1)
BIN, MID = [0, 1, 2, 3, 5, 8, 12, 20], [0, 1, 2, 3.5, 6, 9.5, 15, 22]
def rc(s): return s[::-1].translate(str.maketrans('ACGTacgt', 'TGCAtgca'))
def syng(region):   # the same for the SYNG reads, with 30 x cosine
    z = np.load(f'{G}/feat/syng/{test}/{region}.npz'); R = depth.load('syng', test, region, depth.core(('syng', test, region))[2]); LL = depth.points(R)[0]; M, X, used = z['M'].astype(int), z['X'].astype(float), np.flatnonzero(z['kept']); col = {int(z['keys'][c]): c for c in used if z['isnode'][c]}; w = {c: math.log(len(M) / (M[:, c] > 0).sum()) for c in used}
    people = R.samples[:np_]; frag = collections.defaultdict(list); worst = 0; n = 0
    for r in csv.DictReader(gzip.open(f'{G}/feat/reads/syng/{test}/{region}.tsv.gz', 'rt'), delimiter='\t', quoting=csv.QUOTE_NONE):
        ks = {col[k] for x in r['syncmers'].split(',') if (k := abs(int(x.split(':')[0]))) in col}
        if (r.get('sample') or r['#sample']) in people and ks: have = [sum(M[c][k] > 0 for k in ks) for c in range(len(M))]; frag[r.get('sample') or r['#sample'], r['read']].append(([min(M[c][k] for k in ks if M[c][k]) if have[c] == max(have) else 0 for c in range(len(M))], len(ks) - max(have)))
    for q, p in enumerate(people):
        pairs = random.sample(range(len(R.I)), 6); v = []
        for x in pairs:
            i, j = R.I[x], R.J[x]; t = -.5 * R.depth[q] / 176 * (depth.bases(R.names[i]) + depth.bases(R.names[j])); m = [M[i][c] + M[j][c] for c in used]; a = sum(w[c] * X[q][c] * y for c, y in zip(used, m)); b = math.sqrt(sum(w[c] * y * y for c, y in zip(used, m)) * sum(w[c] * X[q][c] ** 2 for c in used)); t += 30 * a / b if b else 0
            for (s, _), ms in frag.items():
                if s != p: continue
                E = MID[max(y for y, z0 in enumerate(BIN) if z0 <= max(e for _, e in ms))]; lo = [min(u[c] for u, _ in ms) for c in (i, j)]; hi = any(u[c] for u, _ in ms for c in (i, j)); t += math.log(sum(lo) + (.00165 * (1 + 30 * E) if hi else 0) + .00222 * (1 + 30 * E))
            v.append(t)
        d = [v[t] - v[0] - (LL[q, x] - LL[q, pairs[0]]) for t, x in enumerate(pairs)]; worst = max(worst, max(map(abs, d))); n += 5
    print(inp, test, region, f'{len(people)} people, {n} differences between two pairs, fragments {len(frag)}, spread of the values {np.ptp(LL):.1f}, largest difference between the two programs {worst:.2e}', sep='\t', flush=True)
def kmers(s): return [min(s[i:i + 31], rc(s[i:i + 31])) for i in range(len(s) - 30)]
for region in regions:
    if inp == 'syng': syng(region); continue
    seq, walk = {}, {}
    for l in open(f'/moosefs/guarracino/impg-paper/genotype-human-new/cmrg-hprc/graphs/{inp}/{region}/g.gfa'):
        c = l.rstrip('\n').split('\t')
        if c[0] == 'S': seq[c[1]] = c[2].upper()
        elif c[0] == 'P': walk[c[1]] = [('>' if x[-1] == '+' else '<') + x[:-1] for x in c[2].split(',')]
    R = depth.load(inp, test, region, depth.core((inp, test, region))[2]); LL = depth.points(R)[0]; ref = set(kmers(''.join(seq[x[1:]] if x[0] == '>' else rc(seq[x[1:]]) for x in walk[[n for n in R.names if n.lower().startswith('grch38')][0]]))); lost = {}
    text = {n: ''.join(w) + '>' for n, w in walk.items()}; back = {n: ''.join('<>'['><'.index(x[0])] + x[1:] for x in reversed(w)) + '>' for n, w in walk.items()}   # walk as text, both directions
    def places(path, n):   # how often the walk of candidate n holds the path
        def times(t, p): return sum(t.startswith(p, i) and t[i + len(p)] in '<>' for i in range(len(t)) if t[i] == p[0])
        f = times(text[n], path); return f + times(back[n], path)
    memo = {}; people = R.samples[:np_]; rows = collections.defaultdict(lambda: collections.defaultdict(lambda: collections.defaultdict(list)))
    for r in csv.DictReader(gzip.open(f"{G}/feat/reads/{'graph' if inp == 'impgd' else 'graph-wfmash'}/{test}/{region}.tsv.gz", 'rt'), delimiter='\t', quoting=csv.QUOTE_NONE):
        if r['sample'] in people: rows[r['sample']][r['read']][r['mate']].append((int(r['read_end']) - int(r['read_start']) - 5 * int(r['edits']), int(r['edits']), r['path']))
    if any(m != '0' for x in rows.values() for y in x.values() for m in y): rows = {p: {k: y for k, y in x.items() if '0' not in y} for p, x in rows.items()}   # reads without a mate are left out
    worst = 0; n = 0
    for q, p in enumerate(people):
        pairs = random.sample(range(len(R.I)), 6); v = [0.] * 6
        for read, mates in rows[p].items():
            sel = []; E = 0
            for m, ls in mates.items(): b = max(x[0] for x in ls); sel.append([x[2] for x in ls if x[0] > b - 5]); E = max(E, next(x[1] for x in ls if x[0] == b))
            k = max(i for i, x in enumerate(BIN) if x <= E); e1, e0 = .01 * (1 + MID[k]), .003 * (1 + 1.5 * MID[k])
            def copies(c):
                o = []
                for s in sel:
                    for x in s:
                        if (x, c) not in memo: memo[x, c] = places(x, c)
                    o.append(min(sum(memo[x, c] for x in s), 255))
                return min(o), max(o) > 0
            for t, w in enumerate(pairs): (a, fa), (b, fb) = copies(R.names[R.I[w]]), copies(R.names[R.J[w]]); v[t] += math.log(a + b + (e1 if fa or fb else 0) + e0)
        for t, w in enumerate(pairs):
            l = 0
            for c in (R.names[R.I[w]], R.names[R.J[w]]):
                if c not in lost: s = ''.join(seq[x[1:]] if x[0] == '>' else rc(seq[x[1:]]) for x in walk[c]); h = [x in ref for x in kmers(s)]; lost[c] = depth.bases(c) - .9 * sum(not any(h[i:i + 120]) for i in range(len(h) - 119))
                l += lost[c]
            v[t] -= .75 * R.depth[q] / 300 * l
        d = [v[t] - v[0] - (LL[q, w] - LL[q, pairs[0]]) for t, w in enumerate(pairs)]; worst = max(worst, max(map(abs, d))); n += 5   # depth.py leaves out the fragments that are equal for all candidates, so only differences count
    print(inp, test, region, f'{len(people)} people, {n} differences between two pairs, fragments {sum(len(x) for x in rows.values())}, spread of the values {np.ptp(LL):.1f}, largest difference between the two programs {worst:.2e}', sep='\t', flush=True)
