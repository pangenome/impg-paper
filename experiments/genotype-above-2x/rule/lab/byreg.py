"""Right haplotypes per region of a few sums of parts, tune. byreg.py FOLDER MODE PROCESSES OUT.tsv"""
import sys, glob, os
import combo, pickle, numpy as np; from concurrent.futures import ProcessPoolExecutor
def sel(): return {'graph': lambda o: o['G'], 'groups': lambda o: o['S'], 'counts6': lambda o: o['C'] / 6, 'sum': lambda o: o['S'] + .1 * o['C']}
combo.sel = sel
def f(a): return os.path.basename(a[0])[:-4], combo.region(a)
if __name__ == '__main__':
    fo, mode, n, out = sys.argv[1:]; K = list(sel())
    with ProcessPoolExecutor(int(n)) as ex: V = list(ex.map(f, [(x, mode, 'sel') for x in glob.glob(f'{fo}/*.pkl')]))
    with open(out, 'w') as h:
        print('region', *(f'{k}_{d}' for k in K for d in ('1X', '2X', '5X', '30X')), sep='\t', file=h)
        for r, x in sorted(V): print(r, *x[:, :, 0].ravel(), sep='\t', file=h)
