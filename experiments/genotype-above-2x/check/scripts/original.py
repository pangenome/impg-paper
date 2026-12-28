#!/usr/bin/env python3
"""QVs of the calls with the original program of the project: compute_qv of the COSIGT container (edlib 1.2.7, NW) on the sequences, with orientations(), parse_iv() and faidx() taken from 07-score.py as they stand. No lookup in the QV matrices.
Every called sequence of the rule (five inputs) and of impg today (three inputs) against the two true sequences of the person, all people and regions of a set. Sequences stay in local files that are removed at the end of a region.
Usage: original.py SET PROCESSES OUT.tsv   (LOCAL = local folder)   out: region, called name, COSIGT name or own_sequence, true name, QV"""
import csv, collections, os, re, subprocess, sys, tempfile, time
from concurrent.futures import ProcessPoolExecutor
B = '/moosefs/guarracino/impg-paper'; G = f'{B}/genotype-above-2x'; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, f'{G}/scripts'); import harness as h
st, procs, out = sys.argv[1:4]; src = open(f'{HERE}/07-score.py').read(); RC = str.maketrans('ACGTN', 'TGCAN'); X = {'gzip': __import__('gzip'), 'subprocess': subprocess, 'RC': RC, 'R': None}
for a, b in (('def parse_iv(', '\ndef graph_call('), ('def orientations(', '\ndef one_region(')): exec(src[src.index(a):src.index(b)], X)
A = f'{G}/in/cmrg-hprc.fasta/getfasta'; C = f'{B}/genotype-human-cross/%s/cosigt-run/results/bedtools/getfasta'; S = f'{B}/genotype-human-sv/cosigt-run/results/bedtools/getfasta'
P, T = {'cmrg-hprc': (A, A), 'cmrg-hgsvc': (C % 'cmrg-hgsvc',) * 2, 'cmrg-new': (C % 'cmrg-hgsvc', A), 'sv-hprc': (C % 'sv-hprc',) * 2, 'sv-new': (C % 'sv-hprc', S), 'sv-hgsvc': (S, S)}[st]; PART = f'{B}/genotype-human-fair-tux/in/partitions' if st in ('cmrg-hprc', 'sv-hprc', 'sv-new') else f'{B}/genotype-human-sv/partitions'; os.environ['PATH'] = f'{G}/env/bin:' + os.environ['PATH']
def log(m): print(time.strftime('[%F %T %Z]'), m, flush=True)
def fasta(D, r):
    d = {}; n = None
    with X['gzip'].open(f"{D}/{r.split('_')[0]}/{r}/{r}.fasta.gz", 'rt') as f:
        for l in f:
            if l[0] == '>': n = l[1:].split()[0]; d[n] = []
            else: d[n].append(l.strip().upper())
    return {n: ''.join(v) for n, v in d.items()}
def link(D, tmp, r):   # orientations() reads R/bedtools/getfasta/CHR/REGION/REGION.fasta.gz
    p = tempfile.mkdtemp(dir=tmp); os.makedirs(f'{p}/bedtools'); os.symlink(D, f'{p}/bedtools/getfasta'); return X['orientations'](r.split('_')[0], r, p)
def region(a):
    r, need = a; o = []
    with tempfile.TemporaryDirectory(prefix='above2x.check.', dir=os.environ['LOCAL']) as tmp:
        ps, ts = fasta(P, r), fasta(T, r); bp = link(P, tmp, r); bt = bp if P == T else link(T, tmp, r); iv = {n: X['parse_iv'](n) for n in ps}; F = {}
        def put(k, s): F[k] = f'{tmp}/{len(F)}.fa'; open(F[k], 'w').write(f'>x\n{s}\n')
        turn = lambda s, x: s.translate(RC)[::-1] if x == '-' else s
        def closest(n):   # to_cosigt of 07-score.py
            if n in ps: return n
            c, a, b, _ = X['parse_iv'](n); best, bo = None, 0
            for m, (c2, a2, b2, _) in iv.items():
                if c2 == c and min(b, b2) - max(a, a2) > bo: best, bo = m, min(b, b2) - max(a, a2)
            return best
        done = {}
        for n, true in sorted(need.items()):
            m = closest(n); k = ('p', m) if m else ('o', n)
            if k not in F:
                if m: put(k, turn(ps[m], bp[m]))
                else: c, a, b, s = X['parse_iv'](n); f = f'{tmp}/own.fa'; assert not c.startswith('grch38#'), n; X['faidx'](f"{PART}/{r.split('_')[0]}.fa.gz", f'{c}:{a + 1}-{b}', s == '-', f); put(k, ''.join(open(f).read().split('\n')[1:]))
            for t in sorted(true):
                if ('t', t) not in F: put(('t', t), turn(ts[t], bt[t]))
                if (k, t) not in done: done[k, t] = subprocess.run([f'{HERE}/compute_qv', F[k], F['t', t]], check=True, capture_output=True, text=True).stdout.strip()
                o.append((r, n, m or 'own_sequence', t, done[k, t]))
    return r, len(done), o
if __name__ == '__main__':
    need = collections.defaultdict(lambda: collections.defaultdict(set)); n = 0; F5 = f'{G}/features-syng/scores5fac'
    for t in [t for t in h.SET if h.SET[t] == st]:
        V = h.truth(t); L = [f"{G}/rule/calls/{'allw' if 'impgw' in i else 'all'}.{t}.rule.{i}.tsv" for i in ('impgd', 'impgw', 'syng', 'impgd+syng', 'impgw+syng')]
        for f in L:
            for x in csv.DictReader(open(f), delimiter='\t'):
                k = x['sample'], x['region']
                if k in V: n += 1; [need[k[1]][c].update(V[k]) for c in (x['name_1'], x['name_2'])]
        now = [{k: v[:2] for k, v in h.stored(t)[p].items() if v} for p in ('fastga', 'wfmash', 'syng')]
        if os.path.exists(f'{F5}/{t}.syng.score.tsv'): now[2] = {(x['sample'], x['region']): (x['pred_1'], x['pred_2']) for x in csv.DictReader(open(f'{F5}/{t}.syng.score.tsv'), delimiter='\t') if x['status'] == 'ok' and (x['sample'], x['region']) in V}
        for q in now:
            for k, v in q.items(): n += 1; [need[k[1]][c].update(V[k]) for c in v]
    log(f'start {st}: {n} calls, {len(need)} regions, {sum(len(t) for v in need.values() for t in v.values())} pairs of a called name and a true sequence'); tot = 0
    J = sorted(((r, dict(v)) for r, v in need.items()), key=lambda x: int(x[0].split('_')[1]) - int(x[0].split('_')[2]))
    with ProcessPoolExecutor(int(procs)) as ex, open(out, 'w') as f:
        print('region', 'called', 'scored_as', 'true', 'QV', sep='\t', file=f)
        for i, (r, d, o) in enumerate(ex.map(region, J)):
            tot += d; [print(*x, sep='\t', file=f) for x in o]
            if i % 25 == 0: log(f'{i + 1} regions, {tot} alignments')
    log(f'end {st}: {tot} alignments with compute_qv')
