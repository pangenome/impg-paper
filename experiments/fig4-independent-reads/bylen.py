"""Both haplotypes right, share of bases, impg and COSIGT, all regions and those of 10 kb or more, per read set. Usage: python3 -I bylen.py regions.tsv"""
import csv, sys
from collections import Counter, defaultdict
n = defaultdict(Counter)
for x in csv.DictReader(open(sys.argv[1]), delimiter='\t'):
    L = int(x['bp'])
    for c in ('all', '10kb') if L >= 10000 else ('all', 'short'):
        for s in (x['sample'], 'TOTAL'):
            k = n[c, s]; k['regions'] += 1
            if 'true_haplotype_absent' in (x['cosigt'], x['impg']): k['not_scored'] += 1; continue
            k['scored'] += 1; k['bp'] += L; i, z = x['impg'] == 'both_correct', x['cosigt'] == 'both_correct'
            for t, v in (('impg', i), ('cosigt', z)): k[t] += L * v; k[t + '_n'] += v; k[t + '_nocall'] += x[t] == 'no_call'
            k['only_impg'] += i > z; k['only_cosigt'] += z > i; k['only_impg_bp'] += L * (i > z); k['only_cosigt_bp'] += L * (z > i)
print('regions\tsample\tscored\tbp\timpg\tcosigt\timpg_right\tcosigt_right\timpg_nocall\tcosigt_nocall\tonly_impg\tonly_cosigt\tonly_cosigt_bp')
for (c, s), k in sorted(n.items()): print(c, s, k['scored'], k['bp'], f"{k['impg'] / k['bp']:.4f}", f"{k['cosigt'] / k['bp']:.4f}", k['impg_n'], k['cosigt_n'], k['impg_nocall'], k['cosigt_nocall'], k['only_impg'], k['only_cosigt'], k['only_cosigt_bp'], sep='\t')
