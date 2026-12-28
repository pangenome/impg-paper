#!/usr/bin/env python3
"""Best rows of a table of lab.report. Usage: top.py TABLE [INPUT] [N] [PREFIX...]   PREFIX: also the best row (5X + 30X) of the variants that start with it"""
import sys
R = [l.rstrip('\n').split('\t') for l in open(f'/moosefs/guarracino/impg-paper/genotype-above-2x/ideas/ties/tables/{sys.argv[1]}.tsv')][1:]; i = sys.argv[2] if len(sys.argv) > 2 else R[0][0]; n = int(sys.argv[3]) if len(sys.argv) > 3 else 15; R = [r for r in R if r[0] == i]; f = lambda r: [int(x) for x in r[2:6]]
for t, key in (('sum of the four depths', lambda r: -sum(f(r))), ('5X and 30X', lambda r: -sum(f(r)[2:])), ('30X', lambda r: -f(r)[3])):
    print(f'-- {i}: best by {t}'); [print(*r[1:6], *r[10:14], sep='\t') for r in sorted(R, key=key)[:n]]
for p in sys.argv[4:]: q = [r for r in R if r[1].startswith(p)]; m = min(q, key=lambda r: -sum(f(r)[2:])); print('best of', p, ':', *m[1:6], *m[10:14], sep='\t')
