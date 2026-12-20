#!/usr/bin/env python3
# Per-haplotype rtg vcfeval counts of a strict-compare.sh hap/ directory, whole chrV and S288C windows.
# pi: PGGB (baseline) vs impg; ti: minimap2 vs impg; tp: minimap2 vs PGGB. Usage: hapwin.py HAPDIR RUN > TSV
import gzip, os, sys
H, RUN = sys.argv[1:3]
WIN = {'chrV': (0, 10**9), '380-500kb': (380000, 500000), '386134-456380': (386133, 456380), '444-449kb': (444000, 449000)}
def pos(p): return [int(l.split('\t', 2)[1]) for l in gzip.open(p, 'rt') if l[0] != '#']
print('run\tcomparison\thaplotype\twindow\tbase_tp\tfn\tcall_tp\tfp\trecall\tprecision')
for h in open(f'{H}/haplotypes.txt').read().split():
    for c in ('pi', 'ti', 'tp'):
        d = f'{H}/eval/{c}.{h}'
        v = {k: pos(f'{d}/{k}.vcf.gz') for k in ('tp-baseline', 'fn', 'tp', 'fp')}
        for w, (a, b) in WIN.items():
            n = {k: sum(a < x <= b for x in p) for k, p in v.items()}
            r = n['tp-baseline'] + n['fn']; q = n['tp'] + n['fp']
            print(RUN, c, h, w, n['tp-baseline'], n['fn'], n['tp'], n['fp'], f"{n['tp-baseline'] / r:.4f}" if r else 'NA', f"{n['tp'] / q:.4f}" if q else 'NA', sep='\t')
