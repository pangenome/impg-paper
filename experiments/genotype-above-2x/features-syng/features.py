#!/usr/bin/env python3
"""Files of the SYNG path for one chromosome of one test, from the dump of impg (dump-run.sh) and the read walks (GAF of impg map). feat/README.md describes them.
  feat/syng/TEST/REGION.npz            candidates, features, mask, copies on every candidate, reads of every person
  feat/reads/syng/TEST/REGION.tsv.gz   one line per read that holds a syncmer of a candidate of the region
Check for every person and region: the counts of the dump equal the counts over the lines of the reads file.
Usage: features.py TEST CHR DUMP_DIR ALL_PAIRS_FILE GAF_DIR PROCESSES"""
import collections, glob, gzip, io, math, os, re, shutil, sys, tarfile, time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
T, C, DU, ALL, GAF, NP = sys.argv[1:7]; FT = '/moosefs/guarracino/impg-paper/genotype-above-2x/feat'
def log(m): print(f"[{time.strftime('%F %T %Z')}] features {T} {C}: {m}", flush=True)
def edge(a, b): return min((a, b), (-b, -a))   # edge_key of impg
def dump(s):   # (region, lines) of the dump of a person
    with tarfile.open(f'{DU}/{C}.{s}.tar.gz') as t:
        for m in t:
            if 'grch38' in m.name: yield re.sub(r'.*(chr.*)\.tsv', r'\1', m.name), io.TextIOWrapper(t.extractfile(m))
class Region:
    def __init__(s, lines):
        W, s.mask = [], {}
        for l in lines:
            f = l.rstrip('\n').split('\t')
            if f[0] == 'W': W.append((f'{f[1]}:{f[2]}-{f[3]}({f[4]})', [int(x) for x in f[5].split(',')]))
            elif f[0] == 'N': s.mask[int(f[1])] = f[3] == '1'
        s.names = [n for n, _ in W]; nodes = sorted({abs(x) for _, w in W for x in w}); edges = sorted({edge(a, b) for _, w in W for a, b in zip(w, w[1:])}); assert W and nodes == sorted(s.mask)
        s.keys = nodes + edges; s.ix = {k: i for i, k in enumerate(s.keys)}; s.isnode = np.arange(len(s.keys)) < len(nodes); s.M = np.zeros((len(W), len(s.keys)), 'u2')
        for i, (_, w) in enumerate(W):
            for k in w: s.M[i, s.ix[abs(k)]] += 1
            for a, b in zip(w, w[1:]): s.M[i, s.ix[edge(a, b)]] += 1
        s.kept = np.array([not s.mask[k] if isinstance(k, int) else not (s.mask[abs(k[0])] or s.mask[abs(k[1])]) for k in s.keys])
def person(s):
    x = {r: np.zeros(len(g.keys), 'f4') for r, g in R.items()}; y = {r: np.zeros(len(g.keys), 'f4') for r, g in R.items()}; out = {r: [] for r in R}; seen = set(); reads = 0
    for r, lines in dump(s):
        g = R[r]; m = 0; seen.add(r)
        for l in lines:
            f = l.rstrip('\n').split('\t')
            if f[0] == 'N': k = int(f[1]); x[r][g.ix[k]] = int(f[2]); m += 1; assert g.mask[k] == (f[3] == '1'), (s, r, k)
            elif f[0] == 'E': x[r][g.ix[tuple(map(int, f[1].split(',')))]] = math.floor(float(f[2]) + .5)
        assert m == len(g.mask), (s, r, m)
    for l in open(f'{GAF}/{s}.gaf'):
        f = l.rstrip('\n').split('\t'); w = [int(k) for k in f[5].replace('>', ' ').replace('<', ' -').split()]; hit = set(); reads += 1
        for k in {abs(k) for k in w}:   # impg map -o pack counts a syncmer once per read, also when the read holds it twice
            for r, i in AT.get(k, ()): y[r][i] += 1; hit.add(r)
        if not hit: continue
        for a, b in zip(w, w[1:]):
            for r, i in AT.get(edge(a, b), ()): y[r][i] += 1
        n, mate = f[0].rsplit('/', 1); p = f[-1].split(','); assert p[0] == 'qp:B:I' and len(p) == len(w) + 1 and mate in ('1', '2'), (s, f[0])
        t = f"{s}\t{n}\t{mate}\t{f[1]}\t{','.join(f'{a}:{b}' for a, b in zip(w, p[1:]))}\n"
        for r in hit: out[r].append(t)
    for r, v in out.items():
        with gzip.open(f'{GAF}/{r}.{s}.gz', 'wt', 6) as o: o.writelines(v)
    return x, {r: int((x[r] != y[r]).sum()) for r in R}, reads, {r: len(v) for r, v in out.items()}, set(R) - seen
S = sorted(os.path.basename(p).split('.')[1] for p in glob.glob(f'{DU}/{C}.*.tar.gz')); R = {r: Region(l) for r, l in dump(S[0])}; AT = collections.defaultdict(list)
for r, g in R.items():
    for k, i in g.ix.items(): AT[k].append((r, i))
log(f'start: {len(S)} people, {len(R)} regions, dump {DU}, walks {GAF}, {sum(len(g.names) for g in R.values())} candidates, {sum(len(g.keys) for g in R.values())} features, {sum(int(g.kept.sum()) for g in R.values())} after the mask')
anc = collections.defaultdict(dict)   # anchors of every candidate, from the pairs of one candidate with itself
with gzip.open(ALL, 'rt') as f:
    for l in f:
        x = l.split('\t')
        if l[0] == '#' or 'NO_CALL' in x[13]: continue
        a, b = x[10].split(','); n = x[11].split(',')
        if a == b: anc[f"{x[2].split('#')[-1]}_{x[3]}_{x[4]}"][a] = int(n[0])
with ProcessPoolExecutor(min(int(NP), len(S))) as ex: P = dict(zip(S, ex.map(person, S)))
for d in ('syng', 'reads/syng'): os.makedirs(f'{FT}/{d}/{T}', exist_ok=True)
bad = 0
for r, g in R.items():
    X = np.stack([P[s][0][r] for s in S]); k = np.array([str(k) if isinstance(k, int) else f'{k[0]},{k[1]}' for k in g.keys]); a = np.array([anc[r].get(n, -1) for n in g.names], 'i4'); f = f'{FT}/syng/{T}/{r}.npz'
    np.savez_compressed(f + '.tmp.npz', names=np.array(g.names), anchors=a, keys=k, isnode=g.isnode, kept=g.kept, length=np.where(g.isnode, 63, 0).astype('i4'), M=g.M, samples=np.array(S), X=X); os.rename(f + '.tmp.npz', f)
    o = f'{FT}/reads/syng/{T}/{r}.tsv.gz'
    with open(o + '.tmp', 'wb') as h:
        h.write(gzip.compress(b'#sample\tread\tmate\tlength\tsyncmers\n'))
        for s in S:
            with open(f'{GAF}/{r}.{s}.gz', 'rb') as p: shutil.copyfileobj(p, h)
    os.rename(o + '.tmp', o); d = sum(P[s][1][r] for s in S); bad += d; miss = [s for s in S if r in P[s][4]]
    log(f"{r}: {len(g.names)} candidates, {int(g.isnode.sum())} syncmers, {int((~g.isnode).sum())} edges, {int(g.kept.sum())} features after the mask, {sum(P[s][3][r] for s in S)} read lines, {d} counts of the dump differ from the reads, {int((a < 0).sum())} candidates without anchors, people without a dump: {miss}")
log(f'end: {sum(P[s][2] for s in S)} reads with a syncmer, {bad} counts differ')
if bad: sys.exit('the dump and the reads differ')
