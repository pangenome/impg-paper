"""SYNG: share of the syncmers of the candidates that impg uses in each region (the rest is masked), and the haplotypes won and lost by the rule against impg today, by this share. Usage: used.py PROCESSES OUT.tsv TEST..."""
import csv, sys, numpy as np
from concurrent.futures import ProcessPoolExecutor
G = '/moosefs/guarracino/impg-paper/genotype-above-2x'; B = (0, .1, .2, .3, .5, .7, .9, 1.01)
def share(a): z = np.load(f'{G}/feat/syng/{a[0]}/{a[1]}.npz'); M, n, k = z['M'], z['isnode'], z['kept']; return M[:, n & k].sum() / M[:, n].sum()
if __name__ == '__main__':
    D = [x for x in csv.DictReader(open(f'{G}/rule/tables/all.regions.tsv'), delimiter='\t') if x['rule'] == 'rule.syng']; f = open(sys.argv[2], 'w')
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        print('test', 'share_from', 'share_to', 'regions', 'haplotypes', 'right_today', 'right_rule', 'difference', 'regions_worse', sep='\t', file=f)
        for t in sys.argv[3:]:
            d = [x for x in D if x['test'] == t]; s = np.array(list(ex.map(share, [(t, x['region']) for x in d], chunksize=8))); print(t, 'median share used', f'{np.median(s):.3f}', flush=True)
            for a, b in zip(B, B[1:]): i = [x for x, y in zip(d, s) if a <= y < b]; print(t, a, min(b, 1), len(i), *(sum(int(x[k]) for x in i) for k in ('haplotypes', 'impg', 'new', 'difference')), sum(int(x['difference']) < 0 for x in i), sep='\t', file=f)
