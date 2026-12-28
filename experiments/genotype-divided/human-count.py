#!/usr/bin/env python3
"""QV of the calls of human-run.py on the regions where the candidates differ or a haplotype is divided: the branch of the pull request (base) against the trial (half), next to COSIGT and Locityper 1.8.2 on the same people and regions.
A divided call is the sequence of its contigs joined in the order of the region. Any other call is scored as in ../genotype-human/old-bugs-pr/count.py, whose functions this script uses. High is a QV above 33.
Usage: human-count.py COUNT_PY_DIR OUT TEST...  (Slurm, python of genotype-above-2x/env). Out: OUT/TEST.tsv, one row per person, region and program"""
import sys, re, subprocess
from collections import Counter
sys.path.insert(0, sys.argv[1]); import count as c; h = c.h
M = '/moosefs/guarracino/tmp/impg-paper/contigs'
SETS = {'cmrg-hprc': 'cmrg.hprc', 'cmrg-1X': 'cmrg.hprc', 'cmrg-2X': 'cmrg.hprc', 'cmrg-5X': 'cmrg.hprc', 'cmrg-hgsvc': 'cmrg.hgsvc', 'cmrg-new': 'cmrg.hgsvc', 'sv-hprc': 'sv.hprc', 'sv-new': 'sv.hprc', 'sv-hgsvc': 'sv.hgsvc'}
def interval(t, r, n):   # sequence of one contig of the call on the strand of GRCh38
    g, a, b, st = re.fullmatch(r'(.+):(\d+)-(\d+)\(([+-])\)', n).groups()
    x = subprocess.run(['samtools', 'faidx', f"{c.PART[t]}/{r.split('_')[0]}.fa.gz", f'{g}:{int(a) + 1}-{b}'], check=True, capture_output=True, text=True).stdout.split('\n', 1)[1].replace('\n', '').upper()
    if len(x) != int(b) - int(a): raise SystemExit(f'{t} {r}: {len(x)} bases for {n}')
    return x.translate(c.RC)[::-1] if st == '-' else x
def seq(t, r, n): return ''.join(interval(t, r, p) for p in n.split(';')) if ';' in n else c.own_seq(t, r, n)
def main():
    for t in sys.argv[3:]:
        R = {l.strip() for l in open(f'{M}/divided/{SETS[t]}.changed.txt')}; T = {k: v for k, v in h.truth(t).items() if k[1] in R}; memo = {}
        with open(f'{sys.argv[2]}/{t}.tsv', 'w') as o:
            print('test', 'program', 'sample', 'region', 'QV_1', 'QV_2', 'contigs', 'call', sep='\t', file=o)
            for v in ('base', 'half'):
                C = c.calls(f'{M}/human/{t}/{v}/all/run/syng'); n = Counter()
                for k in sorted(T, key=lambda k: k[1]):
                    if k not in C: raise SystemExit(f'{t} {v}: no row for {k}')
                    a = C[k][0]
                    if a is None: q = (None, None)
                    elif (k, a) in memo: q = memo[k, a]
                    else:
                        m = h.mat(h.SET[t], k[1]); i = [None if ';' in x else m.ix(x) for x in a]
                        if None not in i: q = m.pair(*i, *(m.t[x] for x in T[k]))
                        else:
                            y = c.seqs(c.FA[t][1], k[1]); tr = [y[x] for x in T[k]]; s = [seq(t, k[1], x) for x in a]; q = max(((c.qv(s[j], tr[0]), c.qv(s[1 - j], tr[1])) for j in (0, 1)), key=sum); n['aligned'] += 1
                        memo[k, a] = q
                    n['calls'] += 1; n['divided'] += a is not None and any(';' in x for x in a)
                    print(t, v, *k, *('NA' if x is None else f'{x:.3f}' for x in q), '.' if a is None else ','.join(str(x.count(';') + 1) for x in a), 'NO_CALL' if a is None else ','.join(a), sep='\t', file=o)
                c.log(f'{t} {v}: {dict(n)}')
            S = h.stored(t)
            for p in ('cosigt', 'locityper'):
                for k in sorted(T, key=lambda k: k[1]):
                    x = S[p].get(k); print(t, p, *k, *(('NA', 'NA') if x is None else (f'{float(y):.3f}' for y in x[2:4])), '.', '.', sep='\t', file=o)
main()
