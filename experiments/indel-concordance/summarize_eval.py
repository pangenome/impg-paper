#!/usr/bin/env python3
"""Per-type counts of the rtg vcfeval runs of 03-hapeval.sh, summed over haplotypes. Usage: summarize_eval.py HAPDIR
Type of each record as in compare.py (snv, indel by size, other). Prints, per comparison and type: baseline TP, call TP,
FP, FN, precision (call TP / (call TP + FP)) and recall (baseline TP / (baseline TP + FN))."""
import sys, gzip, glob, os, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare import typ, size_bin
H = sys.argv[1]
cnt = collections.defaultdict(collections.Counter)
for d in sorted(glob.glob(f'{H}/eval/*.*#*')):
    comp = os.path.basename(d).split('.')[0]
    for part in ('tp-baseline', 'tp', 'fp', 'fn'):
        p = f'{d}/{part}.vcf.gz'
        if not os.path.exists(p): sys.exit(f'{p} missing')
        for l in gzip.open(p, 'rt'):
            if l[0] == '#': continue
            f = l.split('\t', 6)
            for a in f[4].split(','):
                t, n = typ(f[3].upper(), a.upper())
                for k in ('all', t) + ((f'indel_{size_bin(n)}',) if t == 'indel' else ()):
                    cnt[(comp, k)][part] += 1
print('comparison\ttype\tbase_tp\tcall_tp\tfp\tfn\tprecision\trecall')
order = ['all', 'snv', 'indel'] + [f'indel_{s}' for s in ('1', '2-5', '6-20', '21-50', '>50')] + ['other']
for comp in ('pi', 'ti', 'tp', 'tif', 'tpf'):
    for k in order:
        c = cnt[(comp, k)]
        pr = c['tp'] / (c['tp'] + c['fp']) if c['tp'] + c['fp'] else 0
        rc = c['tp-baseline'] / (c['tp-baseline'] + c['fn']) if c['tp-baseline'] + c['fn'] else 0
        print(f'{comp}\t{k}\t{c["tp-baseline"]}\t{c["tp"]}\t{c["fp"]}\t{c["fn"]}\t{pr:.4f}\t{rc:.4f}')
