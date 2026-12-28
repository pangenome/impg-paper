"""Right haplotypes of the stored calls of the five programs on the tune regions (the hold part is printed only with HOLD=yes)."""
import os, sys; sys.path.insert(0, '/moosefs/guarracino/impg-paper/genotype-above-2x/scripts'); import harness as h
parts = ('tune', 'hold') if os.environ.get('HOLD') == 'yes' else ('tune',)
print('part', 'program', '1X', '2X', '5X', '30X', 'haplotypes', sep='\t')
for q in parts:
    for p in h.PROG:
        o = []
        for t in ('cmrg-1X', 'cmrg-2X', 'cmrg-5X', 'cmrg-hprc'): P = h.part(t); c = h.count({k: v and v[2:] for k, v in h.stored(t)[p].items() if P[k[1]] == q}); o.append(c['high'])
        print(q, p, *o, c['n'], sep='\t')
    o = []
    for t in ('cmrg-1X', 'cmrg-2X', 'cmrg-5X', 'cmrg-hprc'):   # best of FastGA and SYNG, the oracle of the task
        P = h.part(t); A, B = h.stored(t)['fastga'], h.stored(t)['syng']; f = lambda v: 0 if v is None else sum(x > 33 for x in v[2:]); o.append(sum(max(f(A[k]), f(B[k])) for k in A if P[k[1]] == q))
    print(q, 'oracle FastGA or SYNG', *o, c['n'], sep='\t')
