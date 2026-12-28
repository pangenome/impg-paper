"""Every number of claims.txt against tables/recount.tsv. Usage: claims.py"""
import os; from base import *
P = ('haplotypes', 'cosigt', 'locityper', 'fastga', 'wfmash', 'syng', 'rule.impgd', 'rule.impgw', 'rule.syng', 'rule.impgd+syng'); R = {(r['test'], r['regions'], r['program']): r for r in read(f'{ME}/tables/recount.tsv')}; n = bad = 0
for l in open(f'{os.path.dirname(os.path.abspath(__file__))}/claims.txt'):
    if l[0] == '#': continue
    t, x, m, *v = l.split()
    for p, c in zip(P, v):
        f = R[t, x, 'cosigt']['haplotypes'] if p == 'haplotypes' else R[t, x, p][m]; n += 1
        if int(f) != int(c): bad += 1; print('DIFFERENT', t, x, m, p, 'claimed', c, 'found', f)
print(n, 'numbers compared,', bad, 'different')
