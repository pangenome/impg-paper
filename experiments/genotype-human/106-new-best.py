#!/usr/bin/env python3
"""Best available panel sequence for each true haplotype of the leave-all-out tests (cmrg-new, sv-new), as QV_best of the COSIGT paper: the highest QV
(compute_qv of COSIGT, as 07-score.py) over every sequence of the region's panel, GRCh38 and CHM13 included.
Exact and fast: an alignment of edit distance e has a length between max(len) and min(len) + e, so a sequence can beat the best one only when
e <= K = r * min / (1 - r), r = lowest e / max(len) seen so far. edlib gives e up to K, compute_qv runs on the sequences that remain.
The published best sequence is the first one tried, and its QV is recomputed on our sequences.
Usage: TEST=cmrg-new|sv-new 106-new-best.py PANEL_RESULTS TRUTH_RESULTS BED PUBLISHED.tsv.gz EDLIB_CONTAINER OUT.tsv PROCESSES [REGION...]"""
import csv, gzip, os, subprocess, sys, tempfile, time
from concurrent.futures import ProcessPoolExecutor
import edlib
PR, TR, BED, PUB, SIF, OUT, NP = sys.argv[1:8]; ONLY = sys.argv[8:]
def log(m): print(f"[{time.strftime('%FT%T%z')}] 106-new-best: {m}", file=sys.stderr, flush=True)
pub = {(r['sample'], r['region']): r for r in csv.DictReader(gzip.open(PUB, 'rt'), delimiter='\t')}
people = sorted({s for s, _ in pub})
RC = str.maketrans('ACGTN', 'TGCAN')
def seqs(R, c, r):
    """name -> sequence, upper case, on the strand of GRCh38 (more shared 31-mers, as 07-score.py)"""
    d, n = {}, None
    with gzip.open(f'{R}/bedtools/getfasta/{c}/{r}/{r}.fasta.gz', 'rt') as f:
        for l in f:
            if l[0] == '>': n = l[1:].split()[0]; d[n] = []
            else: d[n].append(l.strip().upper())
    d = {n: ''.join(x) for n, x in d.items()}; g = next(x for n, x in d.items() if n.startswith('grch38#'))
    F, V = ({s[i:i + 31] for i in range(len(s) - 30)} for s in (g, g.translate(RC)[::-1]))
    for n, s in d.items():
        q = [s[i:i + 31] for i in range(0, len(s) - 30, 20)]
        if sum(x in V for x in q) > sum(x in F for x in q): d[n] = s.translate(RC)[::-1]
    return d
def region(reg):
    c, a, b = reg; r = f'{c}_{a}_{b}'; t0 = time.time(); P = seqs(PR, c, r); T = seqs(TR, c, r); jobs, rows, nal = [], [], 0
    for s in people:
        tr = sorted(n for n in T if n.split('#')[0] == s)
        if len(tr) != 2: rows.append([s, r, f'truth_{len(tr)}_haplotypes']); continue
        x = pub.get((s, r)); pb = [x['hap_1_best'], x['hap_2_best']] if x else []
        for n in tr:
            t = T[n]; order = [h for h in pb if h in P] + sorted((h for h in P if h not in pb), key=lambda h: abs(len(P[h]) - len(t))); rb, seen = None, []
            for h in order:
                q = P[h]; lo, hi = sorted((len(t), len(q))); k = -1 if rb is None else int(rb * lo / (1 - rb))
                if k >= 0 and hi - lo > k: continue
                nal += 1; e = 0 if q == t else edlib.align(q, t, mode='NW', task='distance', k=k)['editDistance']
                if e < 0: continue
                e = max(e, .5); seen.append((e / (lo + e), h)); rb = min(rb if rb is not None else .999, e / hi)
            keep = [h for m, h in seen if m <= rb]; rows.append([s, r, 'ok', n, len(jobs), len(keep), pb]); jobs += [(h, n) for h in keep]
            for h in pb: jobs.append((h, n)) if h in P else None   # published best, both pairings
    with tempfile.TemporaryDirectory() as d:
        fs = {}
        def f(D, n):
            if (id(D), n) not in fs: fs[id(D), n] = f'{d}/{len(fs)}.fa'; open(fs[id(D), n], 'w').write(f'>x\n{D[n]}\n')
            return fs[id(D), n]
        open(f'{d}/pairs', 'w').write(''.join(f'{f(P, h)}\t{f(T, n)}\n' for h, n in jobs))
        qv = subprocess.run(['apptainer', 'exec', '-B', d, SIF, 'bash', '-c', f'set -euo pipefail; while IFS=$\'\\t\' read -r a b; do compute_qv "$a" "$b"; done < {d}/pairs'], check=True, capture_output=True, text=True).stdout.split()
    if len(qv) != len(jobs): raise SystemExit(f'{r}: {len(qv)} QVs for {len(jobs)} pairs')
    out = []
    for x in rows:
        if x[2] != 'ok': out.append(x + ['NA'] * 6); continue
        s, _, _, n, j, nk, pb = x; q, h = max(((float(qv[i]), jobs[i][0]) for i in range(j, j + nk)), key=lambda v: v[0]); i = j + nk; pq = []
        for y in pb: pq.append(qv[i] if y in P else 'NA'); i += y in P
        p = pub.get((s, r)); out.append([s, r, 'ok', n, h, f'{q:.4f}', len(P), ','.join(pq) or 'NA', f"{p['QV_1_best']},{p['QV_2_best']}" if p else 'NA'])
    log(f'{r}: {len(P)} panel sequences, {nal} of {len(P) * sum(x[2] == "ok" for x in rows)} distances computed, {len(jobs)} compute_qv, {time.time() - t0:.0f} s'); return out
regs = [l.split('\t')[:3] for l in open(BED)]
if ONLY: regs = [x for x in regs if '_'.join(x) in ONLY]
regs.sort(key=lambda x: int(x[1]) - int(x[2])); log(f'start: {len(regs)} regions, {len(people)} people, {NP} processes')
with ProcessPoolExecutor(int(NP)) as ex: res = list(ex.map(region, regs))
with open(OUT, 'w') as o:
    o.write('sample\tregion\tstatus\ttrue\tbest\tQV_best\tpanel_sequences\tQV_of_published_best\tQV_best_published\n')
    for x in res:
        for y in x: o.write('\t'.join(map(str, y)) + '\n')
log(f'end: {sum(map(len, res))} rows to {OUT}')
