#!/usr/bin/env python3
"""The calls of rule/RULE.md, written again by the checker. Steps 1 to 5 in steps.cpp, step 6 and both inputs here. The names of the people only label the output.
Usage: mine.py GROUP PROCESSES OUT_DIR MODE   GROUP = cmrg-hprc | cmrg-hgsvc | sv-hprc | sv-hgsvc (tests with one panel), REGIONS=file limits the regions, LOCAL = local folder
MODE text = the text of RULE.md as it stands, full = with the eight details that only rule.py and fit.cpp have, no-X = full without the detail X:
  broken = a missing mate counts e^-4 on top of the broken pair, first = virtual pairs start 300 bases before the candidate, merge = two lines of a read within 2 bases are one place, likely = only pairs with a probability over 1e-4 can be called,
  round = the expected closeness is rounded to 6 decimals, kept = the depth comes from nodes that impg does not mask,
  coded = every fit is rounded to steps of 5% (0.05 in ln), near = scores within 0.1 count as equal in the choice
Out: OUT_DIR/MODE.TEST.INPUT.tsv: test, sample, region, name_1, name_2, read pairs"""
import collections, glob, math, os, subprocess, sys, tarfile, tempfile, time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
B = '/moosefs/guarracino/impg-paper'; G = f'{B}/genotype-above-2x'; N = f'{B}/genotype-human-new'; HERE = os.path.dirname(os.path.abspath(__file__))
GROUP = {'cmrg-hprc': (['cmrg-1X', 'cmrg-2X', 'cmrg-5X', 'cmrg-hprc'], f'{N}/cmrg-hprc'), 'cmrg-hgsvc': (['cmrg-hgsvc', 'cmrg-new'], f'{N}/cmrg-new'), 'sv-hprc': (['sv-hprc', 'sv-new'], f'{N}/sv-new'), 'sv-hgsvc': (['sv-hgsvc'], f'{B}/genotype-human-sv')}
group, procs, out, mode = sys.argv[1:5]; tests, home = GROUP[group]; ALL = {'broken', 'first', 'merge', 'likely', 'round', 'kept', 'coded', 'near'}; DO = set() if mode == 'text' else ALL if mode == 'full' else ALL - {mode[3:]}; assert mode in ('text', 'full') or (mode[:3] == 'no-' and mode[3:] in ALL)
ENV = dict(os.environ, BROKEN2='1' if 'broken' in DO else '0', FIRST='-300' if 'first' in DO else '0', MERGE='2' if 'merge' in DO else '0', **({'CODED': '1'} if 'coded' in DO else {}))
def log(m): print(time.strftime('[%F %T %Z]'), m, flush=True)
def cosines(M, x, ln):   # impg today: cosine of every pair and of every candidate alone
    w = ln if (ln * x).any() else np.ones(len(ln)); d = M @ (w * x); g = (M * w) @ M.T; q = np.diag(g); y = math.sqrt((w * x * x).sum()); a = np.sqrt(np.maximum(q[:, None] + q + 2 * g, 0)) * y; b = np.sqrt(q) * y
    with np.errstate(all='ignore'): return np.nan_to_num((d[:, None] + d) / a, posinf=0), np.nan_to_num(d / b, posinf=0)
class Panel:   # one input of a region
    def __init__(s, inp, r, tmp):
        s.inp = inp; Z = [np.load(f'{G}/feat/{inp}/{t}/{r}.npz') for t in tests]; z = Z[0]; s.names = [str(n) for n in z['names']]; s.H = len(s.names); assert all([str(n) for n in q['names']] == s.names and (q['kept'] == z['kept']).all() and (q['M'] == z['M']).all() for q in Z[1:])
        M = z['M'].astype(float); node, kept = z['isnode'], z['kept']; once = node & (M == 1).all(0); once = once & kept if 'kept' in DO and (once & kept).any() else once; s.path = [n.rsplit(':', 1)[0] for n in s.names]; s.start = [int(n.rsplit(':', 1)[1].split('-')[0]) for n in s.names]
        if inp == 'syng':
            c = r.split('_')[0]; w = f'{tmp}/{inp}.walks'; k = f'{tmp}/{inp}.mask'; s.L = np.array([int(n.rsplit(':', 1)[1].split('(')[0].split('-')[1]) - a for n, a in zip(s.names, s.start)], float); size = np.where(node, s.L.sum() / M[:, node].sum(), 0)
            with tarfile.open(glob.glob(f'{N}/dump/pos/{group}/{c}.*.tar.gz')[0]) as t: open(w, 'wb').write(t.extractfile(f'./grch38_1_{r}.tsv').read())
            open(k, 'w').write('\n'.join(str(x) for x in z['keys'][node & ~kept])); kind, reads = 'syng', 'syng'; s.tie = z['anchors']
        else: w, k, kind, reads = f'{home}/graphs/{inp}/{r}/g.gfa', '-', 'graph', {'impgd': 'graph', 'impgw': 'graph-wfmash'}[inp]; size = z['length'].astype(float); s.L = M[:, node] @ size[node]; s.tie = z['graph_order']
        s.people = {t: [str(x) for x in q['samples']] for t, q in zip(tests, Z)}; X = {t: q['X'].astype(float) for t, q in zip(tests, Z)}; s.score = {}; a = []
        for t in tests:   # step 4: depth over the bases of the reads
            with open(f'{tmp}/{inp}.{t}.ratio', 'w') as f:
                for p, x in zip(s.people[t], X[t]): bases = (x[node] * size[node]).sum(); depth = (x[once] * size[once]).sum() / size[once].sum() if once.any() else bases / s.L.mean(); print(p, float(depth / 2 / bases) if bases else 0., file=f)
            a.append(f'{t}={G}/feat/reads/{reads}/{t}/{r}.tsv.gz={tmp}/{inp}.{t}.ratio')
        subprocess.run([f'{HERE}/wrap5.sh', kind, w, k, f'{tmp}/{inp}', *a], check=True, env=ENV); got = [l.rstrip('\n').split('\t') for l in open(f'{tmp}/{inp}.names')]; assert [x[0] for x in got] == s.names and np.allclose([float(x[1]) for x in got], s.L), f'{inp} {r}: other candidates'
        s.n = {}
        for t in tests:
            v = np.fromfile(f'{tmp}/{inp}.{t}.bin').reshape(-1, s.H, s.H); s.score[t] = {}
            for i, l in enumerate(open(f'{tmp}/{inp}.{t}.n')): p, n, d, lam = l.split('\t'); s.n[t, p] = int(n); s.score[t][p] = v[i] if float(lam) > 0 else None
        D = M[:, node]; b = size[node] if inp != 'syng' else np.full(node.sum(), 1 / 2.5); more = np.array([(np.clip(x - D, 0, None) * b).sum(1) for x in D]); s.near = np.exp(-1000 * np.maximum(more, more.T) / np.maximum(s.L[:, None], s.L))
        q = M[:, kept]; h = (q > 0).sum(0); ln = np.log(s.H / np.maximum(h, 1)) * (h > 0); s.cos = {(t, p): cosines(q, x[kept], ln) for t in tests for p, x in zip(s.people[t], X[t])}
        s.pair = np.array([[i <= j and (inp != 'syng' or i == j or s.path[i] != s.path[j]) for j in range(s.H)] for i in range(s.H)])
    def order(s, one):   # order of impg between equal pairs, small first
        if s.inp != 'syng': return lambda i, j: '$'.join(s.names[q] for q in sorted((i, j), key=lambda q: s.tie[q]))
        k = lambda q: (-one[q], -int(s.tie[q]), s.path[q], s.start[q]); return lambda i, j: sorted((k(i), k(j)))
    def call(s, S, t, p):   # step 6
        cos, one = s.cos[t, p]; I, J = np.nonzero(s.pair); name = lambda i, j: tuple(s.names[q] for q in sorted((i, j), key=lambda q: (-round(one[q], 12), s.names[q])))
        if S is None and mode == 'text': v = cos[I, J]; k = np.flatnonzero(v >= v.max() - 1e-10); return name(*min(((I[x], J[x]) for x in k), key=lambda x: s.order(one)(*x)))   # no reads: impg today
        v = (cos if S is None else S)[I, J]; k = np.argsort(-v, kind='stable')[:400]; v = v[k]; I, J = I[k], J[k]; P = np.exp(v - v[0])
        if 'likely' in DO: m = P > 1e-4; I, J, v, P = I[m], J[m], v[m], P[m]
        P /= P.sum(); n = s.near; e = np.maximum(n[I][:, I] + n[J][:, J], n[I][:, J] + n[J][:, I]) @ P
        if 'round' in DO: e = np.round(e, 6)
        k = np.flatnonzero(e >= e.max() - 1e-9); k = k[v[k] >= v[k].max() - (.1 if 'near' in DO else 1e-6)]; c = cos[I[k], J[k]]; k = k[c >= c.max() - 1e-10]; return name(*min(((I[x], J[x]) for x in k), key=lambda x: s.order(one)(*x)))
def match(graph, syng):   # the SYNG candidate that overlaps each graph candidate most
    o = []
    for p, a, l in zip(graph.path, graph.start, graph.L): v = [(min(a + l, b + m) - max(a, b), -i) for i, (q, b, m) in enumerate(zip(syng.path, syng.start, syng.L)) if q == p]; v = max(v, default=(0, 0)); o.append(-v[1] if v[0] > 0 else -1)
    return np.array(o)
def region(r):
    t0 = time.time(); O = []
    with tempfile.TemporaryDirectory(prefix='above2x.check.', dir=os.environ['LOCAL']) as tmp: V = {i: Panel(i, r, tmp) for i in ('impgd', 'impgw', 'syng')}
    for t in tests:
        for p in V['impgd'].people[t]:
            for i, s in V.items():
                if p in s.people[t]: O.append((i, t, p, r, *s.call(s.score[t].get(p), t, p), s.n.get((t, p), 0)))
            Y = V['syng'].score[t].get(p)
            for i in ('impgd', 'impgw'):
                s = V[i]; A = s.score[t].get(p)
                if A is not None and Y is not None: y = match(s, V['syng']); C = Y[np.ix_(y, y)]; C[y < 0, :] = np.nan; C[:, y < 0] = np.nan; A = A + .1 * np.where(np.isnan(C), np.nanmin(C), C)
                O.append((f'{i}+syng', t, p, r, *s.call(A, t, p), s.n.get((t, p), 0)))
    return r, time.time() - t0, O
if __name__ == '__main__':
    R = sorted((os.path.basename(f)[:-4] for f in glob.glob(f'{G}/feat/impgd/{tests[0]}/chr*.npz')), key=lambda r: int(r.split('_')[1]) - int(r.split('_')[2])); f = os.environ.get('REGIONS'); R = [r for r in R if not f or r in open(f).read().split()]; C = collections.defaultdict(list); os.makedirs(out, exist_ok=True)
    log(f'start {group} {tests}: {len(R)} regions, mode {mode} {sorted(DO)}, broken2 {ENV["BROKEN2"]} first {ENV["FIRST"]} merge {ENV["MERGE"]}')
    with ProcessPoolExecutor(int(procs)) as ex:
        for k, (r, s, o) in enumerate(ex.map(region, R)):
            for x in o: C[x[1], x[0]].append(x[1:])
            if k % 20 == 0 or s > 1000: log(f'{k + 1} of {len(R)} regions, {r} {s:.0f} s')
    for (t, i), v in C.items():
        with open(f'{out}/{mode}.{t}.{i}.tsv', 'w') as f: print('test', 'sample', 'region', 'name_1', 'name_2', 'pairs', sep='\t', file=f); [print(*x, sep='\t', file=f) for x in sorted(v)]
        log(f'{t} {i}: {len(v)} calls, {sum(x[5] == 0 for x in v)} without read pairs')
    log('end')
