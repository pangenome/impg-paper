#!/usr/bin/env python3
"""QV of the called SYNG sequences that overlap no COSIGT sequence, from the assemblies, against the two true sequences of the person, with the functions of qvmatrix.py (as the project scores the calls of impg today). Sequences are never written.
Usage: own.py PROCESSES CALLS.tsv...   adds to tables/own.tsv: set, region, name, true sequence, QV"""
import csv, os, re, subprocess, sys
from concurrent.futures import ProcessPoolExecutor
B = '/moosefs/guarracino/impg-paper'; G = f'{B}/genotype-above-2x'; sys.path.insert(0, f'{G}/scripts'); import harness as h
A, C = f'{G}/in/cmrg-hprc.fasta/getfasta', f'{B}/genotype-human-sv/cosigt-run/results/bedtools/getfasta'; X = f'{B}/genotype-human-cross/%s/cosigt-run/results/bedtools/getfasta'
TRUE = {'cmrg-hprc': A, 'cmrg-new': A, 'cmrg-hgsvc': X % 'cmrg-hgsvc', 'sv-hprc': X % 'sv-hprc', 'sv-new': C, 'sv-hgsvc': C}; HPRC, HGSVC = f'{B}/genotype-human-fair-tux/in/partitions', f'{B}/genotype-human-sv/partitions'; PANEL = {'cmrg-hprc': HPRC, 'sv-hprc': HPRC, 'sv-new': HPRC, 'cmrg-hgsvc': HGSVC, 'cmrg-new': HGSVC, 'sv-hgsvc': HGSVC}; OUT = f'{G}/rule/tables/own.tsv'
src = open(f'{G}/scripts/qvmatrix.py').read(); Q = {}; exec(src[src.index("import gzip"):src.index("PD, TD")] + 'KMAX = 0.10\n' + src[src.index("RC = "):src.index("def row")], Q)   # seqs() and one() of qvmatrix.py
def region(a):
    st, r, names = a; T = Q['seqs'](TRUE[st], r); o = []; c = r.split('_')[0]
    for n, true in names.items():
        ctg, s, e = h.split(n); f = subprocess.run([f'{G}/env/bin/samtools', 'faidx', f'{PANEL[st]}/{c}.fa.gz', f'{ctg}:{s + 1}-{e}'] + ['-i'] * n.endswith('(-)'), check=True, capture_output=True, text=True).stdout; q = ''.join(f.split('\n')[1:]).upper(); assert len(q) == e - s, (n, len(q))
        for t in sorted(true): d, l = Q['one']((q, T[t])); o.append((st, r, n, t, -1 if d < 0 else -10 * Q['np'].log10(max(d, .5) / max(l, 1))))
    return o
if __name__ == '__main__':
    have = {tuple(l.split('\t')[:4]) for l in open(OUT)} if os.path.exists(OUT) else set(); W = {}
    for f in sys.argv[2:]:
        for x in csv.DictReader(open(f), delimiter='\t'):
            k = x['sample'], x['region']; st = h.SET[x['test']]
            if k not in h.truth(x['test']): continue
            for n in (x['name_1'], x['name_2']):
                if h.mat(st, k[1]).ix(n) is None: [W.setdefault((st, k[1]), {}).setdefault(n, set()).add(t) for t in h.truth(x['test'])[k] if (st, k[1], n, t) not in have]
    print(f'{sum(len(t) for v in W.values() for t in v.values())} pairs of a called and a true sequence, {len(W)} regions', flush=True)
    with ProcessPoolExecutor(int(sys.argv[1])) as ex, open(OUT, 'a') as o:
        for v in ex.map(region, [(*k, v) for k, v in W.items()]): [print(*x[:4], f'{x[4]:.4f}', sep='\t', file=o) for x in v]
    print('end', flush=True)
