#!/usr/bin/env python3
"""The score of impg rebuilt from the files of features.py (rank.py, default weights and edges) against the stored calls, for every person and region of a test.
  same    the first rebuilt pair is the stored pair
  tied    it is another pair, with a score within 1e-10 of the stored pair
  high    haplotypes with QV over 33 of the stored calls and of the first rebuilt pairs (harness.py)
Also: the largest difference of the similarity of the stored pair (impg prints 9 decimals), all pairs of the first person of each chromosome against the full list of impg, and the counts of the reads files against X.
Usage: proof.py TEST PROCESSES   (rows in features-syng/proof/TEST.tsv, summary in TEST.txt)"""
import collections, csv, glob, gzip, os, sys, time, numpy as np
from concurrent.futures import ProcessPoolExecutor
sys.path[:0] = ['/moosefs/guarracino/impg-paper/genotype-above-2x/scripts', os.path.dirname(os.path.abspath(__file__))]
import harness as h, rank as k
T, NP = sys.argv[1], int(sys.argv[2]); X = '/moosefs/guarracino/impg-paper'; N = f'{X}/genotype-human-new'; O = f'{X}/genotype-above-2x/features-syng'
RAW = {'cmrg-hprc': f'{X}/genotype-human-full38/tux09/run/syng', 'sv-hprc': f'{X}/genotype-human-cross/sv-hprc/out/tux07/run/syng'} | {t: f'{N}/{t}/out/all/run/syng' for t in ('cmrg-1X', 'cmrg-2X', 'cmrg-5X', 'sv-new')}   # calls of impg 9d150ec
def log(m): print(f"[{time.strftime('%F %T %Z')}] proof {T}: {m}", flush=True)
def calls(c, s):   # rows of the calls of one person and chromosome: the stored run, or the run of the dump for the panel of the HGSVC (stored calls of 5fac78a)
    import tarfile, io
    if T in RAW: f = open(f'{RAW[T]}/{c}/{s}.default.calls.tsv')
    else: t = tarfile.open(f'{N}/dump/{T}/{c}.{s}.tar.gz'); f = io.TextIOWrapper(t.extractfile('./calls.tsv'))
    return {f"{c}_{x[3]}_{x[4]}": (x[10].split(','), float(x[7]), x[13].strip()) for x in (l.split('\t') for l in f if l[0] != '#')}
def region(r):
    c = r.split('_')[0]; Z = k.load(T, r); ix = {n: i for i, n in enumerate(Z.names)}; out = []; full = None
    for s in Z.samples:
        q, sim, st = CALLS[c, s][r]; z = k.rank(Z, s)
        if z is None or st != 'PASS': out.append((r, s, st, *(q if len(q) == 2 else ('.', '.')), sim, *(('.', '.', 0.) if z is None else (Z.names[z[0][0]], Z.names[z[1][0]], z[2][0])), 0., 0, 0, 'no call' if z is None and st != 'PASS' else 'DIFFERENT')); continue
        a, b, si, _ = z; u = sorted(ix[n] for n in q) if all(n in ix for n in q) else None; e = np.flatnonzero((np.minimum(a, b) == u[0]) & (np.maximum(a, b) == u[1]))[0] if u else -1
        w = 'not a candidate' if e < 0 else 'same' if e == 0 else 'tied' if si[0] - si[e] <= 1e-10 else 'DIFFERENT'
        out.append((r, s, st, *q, sim, Z.names[a[0]], Z.names[b[0]], si[0], si[e] if e >= 0 else 0., int(e), int((si >= si[0] - 1e-10).sum()), w))
    F = glob.glob(f'{O}/dump/{T}/{c}.*.all.tsv.gz')
    if F:   # the full list of impg for one person: pair and similarity at every rank
        s = os.path.basename(F[0]).split('.')[1]; L = []
        for l in gzip.open(F[0], 'rt'):
            x = l.split('\t')
            if l[0] != '#' and f'{c}_{x[3]}_{x[4]}' == r: L.append((x[10], float(x[7])))
        z = k.rank(Z, s, 0); full = (0, 0, 0, 0.) if z is None else (len(L), len(z[0]), sum(p == f'{Z.names[a]},{Z.names[b]}' for (p, _), a, b in zip(L, z[0], z[1])), max((abs(p - q) for (_, p), q in zip(L, z[2])), default=0.))
    z = np.load(f'{k.FT}/{T}/{r}.npz'); y = {s: collections.Counter() for s in Z.samples}; n = 0
    for l in gzip.open(f'{k.FT[:-5]}/reads/syng/{T}/{r}.tsv.gz', 'rt'):   # counts of the reads file
        if l[0] == '#': continue
        f = l.rstrip('\n').split('\t'); w = [int(p.split(':')[0]) for p in f[4].split(',')]; n += 1; y[f[0]].update({str(abs(p)) for p in w}); y[f[0]].update(['%d,%d' % min((p, q), (-q, -p)) for p, q in zip(w, w[1:])])
    d = sum(int((np.array([y[s][t] for t in z['keys'].tolist()], 'f4') != z['X'][i]).sum()) for i, s in enumerate(Z.samples)); return r, out, full, n, d, z['X'].size
R = sorted(os.path.basename(p)[:-4] for p in glob.glob(f'{k.FT}/{T}/*.npz')); P = {c: [str(s) for s in np.load(f'{k.FT}/{T}/{r}.npz')['samples']] for c, r in {r.split('_')[0]: r for r in R}.items()}; CALLS = {(c, s): calls(c, s) for c, S in P.items() for s in S}
log(f'start: {len(R)} regions with files, of {len(h.regions(T))} in the tables of the paper, {len(CALLS)} files of calls'); rows, full, reads, bad, cells = [], [], 0, 0, 0
k.rank(k.load(T, R[0]), P[R[0].split('_')[0]][0])   # compiles before the fork
with ProcessPoolExecutor(NP) as ex:
    for r, o, f, n, d, m in ex.map(region, sorted(R, key=lambda r: int(r.split('_')[1]) - int(r.split('_')[2]))): rows += o; reads += n; bad += d; cells += m; full += [(r, *f)] if f else []
os.makedirs(f'{O}/proof', exist_ok=True); C = collections.Counter(x[-1] for x in rows); G = lambda n: n.split('(')[0]
with open(f'{O}/proof/{T}.tsv', 'w') as o:
    print('region', 'person', 'status', 'stored_1', 'stored_2', 'stored_similarity', 'rebuilt_1', 'rebuilt_2', 'rebuilt_similarity', 'rebuilt_similarity_of_stored', 'rank_of_stored_from_0', 'pairs_within_1e-10', 'result', sep='\t', file=o); [print(*x, sep='\t', file=o) for x in sorted(rows)]
S = h.stored(T)['syng']; F5 = f'{O}/scores5fac/{T}.syng.score.tsv'; S9 = None
if os.path.exists(F5):   # HGSVC panel: harness.py has the calls of impg 9d150ec, the paper has those of 5fac78a (tests.accuracy.tsv, rows impg.syng.5fac78a)
    S9 = S; S = {(x['sample'], x['region']): (x['pred_1'], x['pred_2'], float(x['QV_1']), float(x['QV_2'])) if x['status'] == 'ok' else None for x in csv.DictReader(open(F5), delimiter='\t') if h.name(x['method']) == 'syng' and (x['sample'], x['region']) in S9}; assert S.keys() == S9.keys()
new = {(x[1], x[0]): (x[6], x[7]) if x[6] != '.' else None for x in rows}; raw = {(x[1], x[0]): (x[3], x[4]) if x[3] != '.' else None for x in rows}; have = {r for r in R if os.path.exists(f'{h.G}/qv/{h.SET[T]}/{r}.npz')}; key = {i for i in set(S) & set(new) if i[1] in have}; q = h.score(T, {i: new[i] for i in key}); own = [i for i in key if q[i] == 'own']
for i in own:
    if new[i] and raw[i] and sorted(new[i]) == sorted(raw[i]): q[i] = S[i][2:]   # no COSIGT sequence overlaps the call: QVs of the stored call
def cos(i, p): m = h.mat(h.SET[T], i[1]); return p and sorted(str(m.ix(n)) for n in p[:2])   # a call as sequences of COSIGT, the names of the tables of the paper
eq = sum(cos(i, S[i]) == cos(i, new[i]) for i in key)
a, b = h.count({i: S[i] and S[i][2:] for i in key}), h.count(q); lev = lambda v: None if v is None or v == 'own' else tuple(sorted(x > 33 for x in v)); mv = [(lev(S[i] and S[i][2:]), lev(q[i])) for i in key]
old = [] if S9 is None else [f"calls of impg 9d150ec that harness.py gives for this test: haplotypes {dict(h.count({i: S9[i] and S9[i][2:] for i in key}))}, same call as 5fac78a in {sum((S9[i] and S9[i][:2]) == (S[i] and S[i][:2]) for i in key)} of {len(key)} person-regions"]
with open(f'{O}/proof/{T}.txt', 'w') as o:
    for m in (*old, f'person-regions with files {len(rows)}, in the tables of the paper {len(S)}, in both and with QVs {len(key)} (regions without the QVs of all sequences: {len(R) - len(have)}), rebuilt call = call in the tables, as sequences of COSIGT: {eq}', f'result {dict(C)}', f"largest difference of the similarity of the stored pair {max((abs(x[5] - x[9]) for x in rows if x[-1] in ('same', 'tied', 'DIFFERENT') and x[10] >= 0 and x[2] == 'PASS'), default=0):.2e}",
        f'person-regions with more than one pair within 1e-10 of the first {sum(x[11] > 1 for x in rows)}', f'haplotypes stored {dict(a)}', f'haplotypes rebuilt {dict(b)}', f'person-regions with other numbers of haplotypes over 33: {sum(x != y for x, y in mv)}, calls without a COSIGT sequence {len(own)}, of these not the stored pair {sum(q[i] == "own" for i in own)}',
        f'full list of impg for one person per chromosome: {len(full)} regions, {sum(x[1] for x in full)} pairs of impg, {sum(x[2] for x in full)} rebuilt, same pair at the same rank {sum(x[3] for x in full)}, largest difference of the similarity {max((x[4] for x in full), default=0):.2e}',
        f'reads files: {reads} lines, {bad} of {cells} counts differ from X', f"TABLE\t{T}\t{len(key)}\t{sum(x[-1] in ('same', 'tied', 'no call') for x in rows if (x[1], x[0]) in key)}\t{a['high']}\t{b['high']}"): print(m, file=o); log(m)
