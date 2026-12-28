"""The final tables from all.tsv, allw.tsv (and hold.tsv, holdw.tsv): one row per test, one column per program. Usage: nine.py TABLE_DIR   writes nine.over33.tsv, nine.to17.tsv (QV up to 17 or no call), the same for the regions under and over 12 kb, and for the hold regions"""
import csv, os, sys
D = sys.argv[1]; N = {'cosigt': 'cosigt', 'locityper': 'locityper', 'fastga': 'fastga_now', 'wfmash': 'wfmash_now', 'syng': 'syng_now', 'rule.impgd': 'fastga_new', 'rule.impgw': 'wfmash_new', 'rule.syng': 'syng_new', 'rule.impgd+syng': 'fastga_syng_new', 'rule.impgw+syng': 'wfmash_syng_new'}
def read(*fs): return [r for f in fs if os.path.exists(f'{D}/{f}') for r in csv.DictReader(open(f'{D}/{f}'), delimiter='\t') if r['rule'] in N]
def write(name, rows, n, v):
    T = {}
    for r in rows: x = T.setdefault(r['test'], {'haplotypes': r[n]}); y = v(r); k = N[r['rule']]; assert k not in x or x[k] == y, (name, r['test'], k); x[k] = y
    with open(f'{D}/{name}.tsv', 'w') as f: print('test', 'haplotypes', *N.values(), sep='\t', file=f); [print(t, x['haplotypes'], *(x.get(k, 'NA') for k in N.values()), sep='\t', file=f) for t, x in T.items()]
    print(name, open(f'{D}/{name}.tsv').read(), sep='\n')
A, H = read('all.tsv', 'allw.tsv'), read('hold.tsv', 'holdw.tsv'); bad = lambda r: int(r['to_17']) + int(r['no_call'])
for s, X in (('nine', A), ('hold4', H)):
    write(f'{s}.over33', X, 'haplotypes', lambda r: int(r['over_33'])); write(f'{s}.to17', X, 'haplotypes', bad)
    for k in ('under_12kb', 'over_12kb'): Y = [r for r in X if int(r[k])]; write(f'{s}.over33.{k}', Y, k, lambda r: int(r[f'over_33_{k}'])); write(f'{s}.to17.{k}', Y, k, lambda r: int(r[f'to_17_{k}']))
