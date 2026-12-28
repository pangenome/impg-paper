"""Share of the bases where both haplotypes are right, impg and COSIGT, all regions and those of 10 kb or more, per read set, and cases by the called haplotypes. Usage: python3 -I bylen.py regions.tsv"""
import csv, sys
from collections import Counter, defaultdict
n = defaultdict(Counter)
for x in csv.DictReader(open(sys.argv[1]), delimiter='\t'):
    if x['who'] == 'not_scored': continue
    L = int(x['bp'])
    for c in ('all', '10kb') if L >= 10000 else ('all', 'short'):
        for s in (x['sample'], 'TOTAL'):
            k = n[c, s]; k['scored'] += 1; k['bp'] += L; k[x['who']] += 1
            for t in ('impg', 'cosigt'): k[t] += int(x[t + '_bp']); k[t + '_nocall'] += x[t] == 'no_call'
print('regions\tsample\tscored\tbp\timpg\tcosigt\timpg_nocall\tcosigt_nocall\tboth\tonly_impg\tonly_cosigt\tnone')
for (c, s), k in sorted(n.items()): print(c, s, k['scored'], k['bp'], f"{k['impg'] / k['bp']:.4f}", f"{k['cosigt'] / k['bp']:.4f}", *(k[y] for y in ('impg_nocall', 'cosigt_nocall', 'both', 'only_impg', 'only_cosigt', 'none')), sep='\t')
