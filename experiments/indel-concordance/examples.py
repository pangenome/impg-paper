#!/usr/bin/env python3
"""Random examples of classify.py rows, with context.py output. Usage: examples.py CLASS.tsv HAPDIR TRUTHDIR REF.fa SEED
One example per class and size bin (1, 2-5, >5 bp), drawn with random.seed(SEED); shown for its best haplotype."""
import sys, random, subprocess, os
tsv, H, T, ref, seed = sys.argv[1:6]; random.seed(int(seed))
here = os.path.dirname(os.path.abspath(__file__))
rows = [l.rstrip('\n').split('\t') for l in list(open(tsv))[1:]]
for c in dict.fromkeys(r[5] for r in rows):
    for lo, hi in ((1, 1), (2, 5), (6, 10 ** 9)):
        cand = [r for r in rows if r[5] == c and lo <= int(r[3]) <= hi and r[6]]
        if not cand: continue
        r = random.choice(cand); hs = [x.split(':') for x in r[6].split(';')]
        h = min(hs, key=lambda x: int(x[1]))[0]
        carriers = ','.join(x[0] for x in hs)
        print(f'## {c} | {r[4]} {r[3]} bp | POS {r[0]} {r[1][:30]}>{r[2][:30]} | {len(hs)} carriers: {carriers}')
        print(subprocess.run(['python3', '-I', f'{here}/context.py', H, T, ref, h, r[0], '12'], capture_output=True, text=True, check=True).stdout)
