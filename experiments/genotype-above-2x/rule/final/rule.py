#!/usr/bin/env python3
"""The rule of RULE.md: a pair of candidates is scored by the read pairs that fit it and by the read pairs that it should have. No true sequence and no quality value is opened here.
Usage: rule.py TEST PROCESSES OUT_PREFIX INPUT [INPUT]   TEST as in harness.py, INPUT = impgd (FastGA graph), impgw (wfmash graph) or syng. With a graph and syng also the calls of both together (GRAPH+syng)
Out: OUT_PREFIX.rule.INPUT.tsv and, for the control without virtual pairs (phi = 0), OUT_PREFIX.simple.INPUT.tsv: test, sample, region, name_1, name_2 (the first has the higher cosine alone), expected number of right haplotypes, score. OUT_PREFIX.INPUT[+INPUT].cost.tsv: region, candidates, read pairs, seconds of processor of each step"""
import glob, math, os, resource, subprocess, sys, tarfile, tempfile, time
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'NUMBA_NUM_THREADS'): os.environ[v] = '1'
import numpy as np, numba as nb
from concurrent.futures import ProcessPoolExecutor
ETA, ALPHA, KAPPA, PHI, CLOSE, BOTH, HOLD = .01, .15, .5, .2, 1000, .1, .3   # RULE.md
M = '/moosefs/guarracino/impg-paper'; G = f'{M}/genotype-above-2x'; N = f'{M}/genotype-human-new'; HERE = os.path.dirname(os.path.abspath(__file__))
PANEL = {'cmrg-hgsvc': (f'{N}/cmrg-new', 'cmrg-hgsvc'), 'cmrg-new': (f'{N}/cmrg-new', 'cmrg-hgsvc'), 'sv-hprc': (f'{N}/sv-new', 'sv-hprc'), 'sv-new': (f'{N}/sv-new', 'sv-hprc'), 'sv-hgsvc': (f'{M}/genotype-human-sv', 'sv-hgsvc')}   # graphs and positions of the syncmers of each test
READS = {'impgd': 'graph', 'impgw': 'graph-wfmash', 'syng': 'syng'}; VAL = np.where(np.arange(256) == 0, 0, np.exp(np.arange(256) * .05 - 9)); RND = np.random.default_rng(1).integers(1, 2 ** 63, 4096, 'u8')
LN = np.stack([np.log(ETA * math.exp(ALPHA * c) + VAL[:, None] + VAL[None, :]) for c in range(26)]).astype('f4')   # ln(background + S_i + S_j) for every whole number of C
def log(m): print(f"[{time.strftime('%F %T %Z')}] {m}", flush=True)
def fit(*a):   # fit.cpp and its file
    subprocess.run([f'{HERE}/fit', *a], check=True, stdout=subprocess.DEVNULL); b = open(a[3], 'rb').read(); os.remove(a[3]); H, R, P, n = np.frombuffer(b, 'i8', 4); o = 32; out = []
    for t, k in (('i8', H), ('u1', R * (H + 1)), ('i8', P + 1), ('i4', n), ('i4', n)): out.append(np.frombuffer(b, t, k, o)); o += k * np.dtype(t).itemsize
    s = b[o:].decode().split('\n')[:-1]; return s[:H], s[H:], out[0].astype(float), out[1].reshape(R, H + 1), *out[2:]
@nb.njit(cache=True, fastmath=True)
def sums(row, cnt, f, LN):   # sum over the distinct fits of count x weight of the group x ln(background + S_i + S_j), upper triangle
    H = row.shape[1] - 1; A = np.zeros((H, H))
    for k in range(len(row)):
        r = row[k]; w = cnt[k] * f[k]; t = LN[r[H] // 10]
        for i in range(H):
            u = t[r[i]]; a = A[i]
            for j in range(i, H): a[j] += w * u[r[j]]
    return A
@nb.njit(cache=True, fastmath=True)
def expected(P, I, J, near):   # expected number of right haplotypes of every pair of the list, when the pairs have the probabilities P
    e = np.zeros(len(P))
    for x in range(len(P)):
        i, j = I[x], J[x]
        for y in range(len(P)): a, b = I[y], J[y]; e[x] += P[y] * max(near[i, a] + near[j, b], near[i, b] + near[j, a])
    return e
class Input:   # one input of a region: score(person) gives the matrix of the pairs
    def __init__(s, inp, test, region, tmp):
        t0 = time.process_time(), sum(resource.getrusage(resource.RUSAGE_CHILDREN)[:2]); z = np.load(f'{G}/feat/{inp}/{test}/{region}.npz'); s.inp = inp; s.names = [str(x) for x in z['names']]; s.people = [str(x) for x in z['samples']]; s.H = len(s.names); g, p = PANEL.get(test, (f'{N}/cmrg-hprc', 'cmrg-hprc')); a = [f'{tmp}/{inp}']
        if inp == 'syng':
            with tarfile.open(glob.glob(f"{N}/dump/pos/{p}/{region.split('_')[0]}.*.tar.gz")[0]) as b: open(f'{tmp}/walks', 'wb').write(b.extractfile(f'./grch38_1_{region}.tsv').read())
            np.savetxt(f'{tmp}/mask', z['keys'][z['isnode'] & ~z['kept']].astype('i8'), '%d'); c = ['syng', f'{tmp}/walks']; a.append(f'{tmp}/mask')
        else: c = ['graph', f'{g}/graphs/{inp}/{region}/g.gfa']
        s.t = [time.process_time() - t0[0]]; k = lambda: sum(resource.getrusage(resource.RUSAGE_CHILDREN)[:2]); t1 = k(); n, who, s.L, s.row, s.ptr, s.idx, s.cnt = fit(*c, f'{G}/feat/reads/{READS[inp]}/{test}/{region}.tsv.gz', *a); t2 = k(); assert n == s.names, f'{inp} {region}: other candidates'
        _, v, _, vrow, vptr, vidx, vcnt = fit(*c, 'virtual', *a); s.t += [t2 - t1, k() - t2]; t3 = time.process_time(); assert v == n; s.at = {x: i for i, x in enumerate(who)}
        node, kept, C = z['isnode'], z['kept'], z['M'].astype(float); one = node & (C.min(0) == 1) & (C.max(0) == 1); s.core = one & kept if (one & kept).any() else one; s.node = node
        s.len = z['length'].astype(float) if inp != 'syng' else np.where(node, s.L.sum() / C[:, node].sum(), 0.); s.X = z['X'].astype(float); w = C[:, node] * (s.len[node] if inp != 'syng' else .4)   # one changed base takes 2.5 syncmers away
        far = np.array([np.maximum(np.maximum(x - w, 0).sum(1), np.maximum(w - x, 0).sum(1)) for x in w]); s.near = np.exp(-CLOSE * far / np.maximum(np.maximum(s.L[:, None], s.L), 1))
        q = C[:, kept]; m = (q > 0).sum(0); s.w = np.log(s.H / np.maximum(m, 1)) * (m > 0); s.q, s.kept, s.gram = q, kept, (q * s.w) @ q.T; s.order = z['graph_order'] if inp != 'syng' else z['anchors']
        s.hash = lambda r: ((VAL[r[:, :-1]] >= HOLD) * RND[:s.H]).sum(1, dtype='u8'); s.key, inv = np.unique(s.hash(vrow), return_inverse=True); s.E = np.zeros((len(s.key), s.H))   # groups, and the bases where a read pair of the group can start on every candidate
        for i in range(s.H): a, b = vptr[i], vptr[i + 1]; np.add.at(s.E[:, i], inv.ravel()[vidx[a:b]], vcnt[a:b])
        if inp != 'syng': rest = s.L - s.E.sum(0); s.E = np.vstack([s.E, rest - rest.min()]); s.key = np.append(s.key, 0)   # what the step of the virtual pairs leaves over
        s.t.append(time.process_time() - t3)
    def cosine(s, p):   # the present score of impg, of all pairs and of every candidate alone
        x = s.X[s.people.index(p), s.kept]; w, g = s.w, s.gram
        if not (w * x).any(): w = np.ones(len(x)); g = s.q @ s.q.T
        d = s.q @ (w * x); n = np.diag(g); y = math.sqrt((w * x * x).sum()); a, b = np.sqrt(np.maximum(n[:, None] + n + 2 * g, 0)) * y, np.sqrt(n) * y; return np.divide(d[:, None] + d, a, out=np.zeros_like(g), where=a > 0), np.divide(d, b, out=np.zeros(s.H), where=b > 0)
    def score(s, p):   # the matrix of the rule and that of the control
        i = s.at.get(p); s.n = 0
        if i is None: return None, None
        idx, cnt = s.idx[s.ptr[i]:s.ptr[i + 1]], s.cnt[s.ptr[i]:s.ptr[i + 1]].astype(float); s.n = int(cnt.sum()); x = s.X[s.people.index(p)]; bases = (x[s.node] * s.len[s.node]).sum(); depth = (x[s.core] * s.len[s.core]).sum() / s.len[s.core].sum() if s.core.any() else bases / s.L.mean()
        lam = depth / 2 * s.n / bases if bases else 0.   # read pairs per base of one haplotype
        if not lam: return None, None
        full = lambda A, e: np.triu(A - e[:, None] - e) + np.triu(A - e[:, None] - e, 1).T; row = s.row[idx]; key, g = np.unique(np.concatenate([s.hash(row), s.key]), return_inverse=True); g = g.ravel(); a, b = g[:len(row)], g[len(row):]; f = 1 / (1 + PHI * np.bincount(a, cnt, len(key))); return full(sums(row, cnt, f[a], LN), KAPPA * lam * (f[b] @ s.E)), full(sums(row, cnt, np.ones(len(row)), LN), KAPPA * lam * s.L)
def call(s, S, p):   # the pair with the highest expected number of right haplotypes, then the highest score, then the order of impg
    cos, one = s.cosine(p); S = cos if S is None else S; path = [x.rsplit(':', 1)[0] for x in s.names]; S = np.where((np.array(path)[:, None] != np.array(path)) | np.eye(s.H, dtype=bool), S, -np.inf) if s.inp == 'syng' else S   # two copies of one contig are no pair
    I, J = np.triu_indices(s.H); v = S[I, J]; k = np.argsort(-v, kind='stable')[:400]; P = np.exp(v[k] - v[k[0]]); k = k[P > 1e-4]; P = P[P > 1e-4]; e = np.round(expected(P / P.sum(), I[k], J[k], s.near), 6) + 1e-9 * (v[k] - v[k[0]]); k = k[e >= e.max() - 1e-10]; c = cos[I[k], J[k]]; k = k[c >= c.max() - 1e-10]
    if s.inp == 'syng': r = lambda i: (-one[i], -s.order[i], path[i], int(s.names[i].rsplit(':', 1)[1].split('-')[0])); i, j = min((sorted((I[x], J[x]), key=r) for x in k), key=lambda y: (r(y[0]), r(y[1])))
    else: i, j = min(((I[x], J[x]) for x in k), key=lambda y: '$'.join(s.names[q] for q in sorted(y, key=lambda q: s.order[q]))); i, j = sorted((i, j), key=lambda q: (-round(one[q], 12), s.names[q]))
    return s.names[i], s.names[j], f'{e.max():.6f}', f'{S[i, j]:.4f}'
def overlap(graph, syng):   # the SYNG candidate that overlaps each graph candidate most, -1 = none
    f = lambda n: (lambda c, x: (c, *map(int, x.split('(')[0].split('-'))))(*n.rsplit(':', 1)); q = [f(n) for n in syng]; o = []
    for n in graph: c, a, b = f(n); z = max(((min(b, y) - max(a, x), i) for i, (d, x, y) in enumerate(q) if d == c), default=(0, -1)); o.append(z[1] if z[0] > 0 else -1)
    return np.array(o)
def one(a):
    test, region, inputs = a; O = {}; T = {}
    with tempfile.TemporaryDirectory(prefix='above2x.rule.', dir='/dev/shm') as tmp: V = [Input(i, test, region, tmp) for i in inputs]
    y = overlap(V[0].names, V[1].names) if len(V) == 2 else None; t = np.zeros(2)
    for p in V[0].people:
        S = []
        for q, s in enumerate(V):
            t0 = time.process_time(); S.append(s.score(p)); t[q] += time.process_time() - t0; T[s.inp] = T.get(s.inp, 0) + s.n
            for k, name in enumerate(('rule', 'simple')): t0 = time.process_time(); O.setdefault(f'{name}.{s.inp}', []).append((test, p, region, *call(s, S[-1][k], p))); t[q] += (time.process_time() - t0) * (k == 0)
        if y is not None:
            for k, name in enumerate(('rule', 'simple')):
                A = S[0][k]
                if A is not None and S[1][k] is not None: B = np.where((y[:, None] < 0) | (y < 0), np.nan, S[1][k][np.ix_(y, y)]); A = A + BOTH * np.where(np.isnan(B), np.nanmin(B), B)
                O.setdefault(f"{name}.{'+'.join(inputs)}", []).append((test, p, region, *call(V[0], A, p)))
    return O, [(region, s.inp, s.H, len(V[0].people), T[s.inp], *(f'{x:.2f}' for x in s.t), f'{t[q]:.2f}') for q, s in enumerate(V)]
if __name__ == '__main__':
    test, n, out, *inputs = sys.argv[1:]; assert len(inputs) == 1 or (len(inputs) == 2 and inputs[1] == 'syng' and inputs[0] != 'syng'); t0 = time.time(); size = lambda r: int(r.split('_')[1]) - int(r.split('_')[2]); R = sorted((os.path.basename(f)[:-4] for f in glob.glob(f'{G}/feat/{inputs[0]}/{test}/chr*.npz')), key=size); part = os.environ.get('REGIONS'); R = [r for r in R if not part or r in set(open(part).read().split())]
    log(f'start {test} {inputs}: {len(R)} regions, {n} processes, eta {ETA} alpha {ALPHA} kappa {KAPPA} phi {PHI} closeness {CLOSE} both {BOTH}'); O, C = {}, []
    with ProcessPoolExecutor(int(n)) as ex:
        for k, (o, c) in enumerate(ex.map(one, [(test, r, inputs) for r in R])):
            [O.setdefault(i, []).extend(v) for i, v in o.items()]; C += c
            if k % 50 == 0: log(f'{k + 1} regions')
    for i, v in O.items():
        with open(f'{out}.{i}.tsv', 'w') as f: print('test', 'sample', 'region', 'name_1', 'name_2', 'expected_right', 'score', sep='\t', file=f); [print(*x, sep='\t', file=f) for x in sorted(v)]
    with open(f"{out}.{'+'.join(inputs)}.cost.tsv", 'w') as f: print('region', 'input', 'candidates', 'people', 'read_pairs', 'load_s', 'fit_reads_s', 'fit_virtual_s', 'prepare_s', 'score_s', sep='\t', file=f); [print(*x, sep='\t', file=f) for x in C]
    log(f"end {test}: {({i: len(v) for i, v in O.items()})} calls, {time.time() - t0:.0f} s, processor seconds {({i: [round(sum(float(x[k]) for x in C if x[1] == i)) for k in range(5, 10)] for i in inputs})} (load, fit reads, fit virtual, prepare, score), largest process {max(resource.getrusage(w).ru_maxrss for w in (resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN)) / 1024:.0f} MB")
