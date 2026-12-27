#!/usr/bin/env python3
"""QV of every sequence of a region's panel against every true haplotype of the people of a test, so that any call can be scored by lookup.
QV = -10 log10(max(0.5, edit distance) / alignment length), edlib NW, sequences on the strand of GRCh38, as COSIGT's compute_qv in 07-score.py.
Distances above KMAX of the longer sequence are not computed (QV under about 10): qv = -1 there.
Usage: qvmatrix.py PANEL_FASTA_DIR TRUTH_FASTA_DIR BED OUT_DIR PROCESSES PART PARTS [REGION...]   (DIR/CHR/REGION/REGION.fasta.gz)
Out: OUT_DIR/REGION.npz with panel (names), truth (names), qv (panel x truth), dist, plen, tlen"""
import gzip, os, re, sys, time
from concurrent.futures import ProcessPoolExecutor
import edlib, numpy as np
PD, TD, BED, OUT, NP, PART, PARTS = sys.argv[1:8]; ONLY = set(sys.argv[8:]); KMAX = 0.10
def log(m): print(f"[{time.strftime('%FT%T%z')}] qvmatrix: {m}", flush=True)
RC = str.maketrans('ACGTN', 'TGCAN')
def seqs(D, r):
    c = r.split('_')[0]; d, n = {}, None
    with gzip.open(f'{D}/{c}/{r}/{r}.fasta.gz', 'rt') as f:
        for l in f:
            if l[0] == '>': n = l[1:].split()[0]; d[n] = []
            else: d[n].append(l.strip().upper())
    d = {n: ''.join(x) for n, x in d.items()}; g = next(x for n, x in d.items() if n.startswith('grch38#'))
    F, V = ({s[i:i + 31] for i in range(len(s) - 30)} for s in (g, g.translate(RC)[::-1]))
    for n, s in d.items():
        q = [s[i:i + 31] for i in range(0, len(s) - 30, 20)]
        if sum(x in V for x in q) > sum(x in F for x in q): d[n] = s.translate(RC)[::-1]
    return d
def alen(cig): return sum(int(x) for x in re.findall(r'\d+', cig))
def one(a):
    q, t = a
    if q == t: return 0, len(t)
    m = max(len(q), len(t)); k = int(KMAX * m)
    if abs(len(q) - len(t)) > k: return -1, 0
    e = edlib.align(q, t, mode='NW', task='distance', k=k)['editDistance']
    if e < 0: return -1, 0
    if e > 0.03 * m: return e, m   # QV under 15.3: the alignment length moves the QV by less than 0.13
    return e, alen(edlib.align(q, t, mode='NW', task='path', k=e)['cigar'])
def row(a):
    r, i = a; P, T, pn, tn = D[r]; return r, i, [one((P[pn[i]], T[n])) for n in tn]
regs = ['_'.join(l.split('\t')[:3]) for l in open(BED)]; regs = [r for r in regs if not ONLY or r in ONLY]
regs = sorted(regs, key=lambda r: int(r.split('_')[1]) - int(r.split('_')[2]))[int(PART)::int(PARTS)]
regs = [r for r in regs if not os.path.exists(f'{OUT}/{r}.npz')]; os.makedirs(OUT, exist_ok=True)
log(f'start: {len(regs)} regions, part {PART} of {PARTS}, {NP} processes, KMAX {KMAX}')
D = {}
for r in regs:
    P = seqs(PD, r); T = P if PD == TD else seqs(TD, r); D[r] = (P, T, sorted(P), sorted(n for n in T if n.split('#')[0].lower() not in ('grch38', 'chm13')))
log(f'sequences read: {sum(len(x[0]) for x in D.values())} panel, {sum(len(x[3]) for x in D.values())} true')
R = {r: {} for r in regs}
with ProcessPoolExecutor(int(NP)) as ex:   # fork: the workers share D
    for r, i, v in ex.map(row, [(r, i) for r in regs for i in range(len(D[r][2]))], chunksize=1):
        R[r][i] = v
        if len(R[r]) == len(D[r][2]):
            P, T, pn, tn = D[r]; e = np.array([[x[0] for x in R[r][i]] for i in range(len(pn))]); L = np.array([[x[1] for x in R[r][i]] for i in range(len(pn))])
            qv = np.where(e < 0, -1, -10 * np.log10(np.maximum(e, .5) / np.maximum(L, 1))); f = f'{OUT}/{r}.npz'
            np.savez_compressed(f + '.tmp.npz', panel=pn, truth=tn, qv=qv.astype('f4'), dist=e.astype('i4'), plen=[len(P[n]) for n in pn], tlen=[len(T[n]) for n in tn]); os.rename(f + '.tmp.npz', f)
            log(f'{r}: {len(pn)} x {len(tn)}, {(e < 0).sum()} pairs over the limit'); R[r] = {}
log('end')
