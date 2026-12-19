#!/usr/bin/env python3
# Tables of run.sh: summary.tsv (one row per --max-allele-length L) and hap.tsv (one row per L and haplotype).
# Usage: summarize.py RUNDIR "L1 L2 ..." OUTDIR
import re, sys
W, LS, O = sys.argv[1], sys.argv[2].split(), sys.argv[3]
def rows(path): return [l.rstrip('\n').split('\t') for l in open(path)]
summ, hap = [], []
for L in LS:
    d = f'{W}/L{L}'
    rec = {r[0]: r[1] for r in rows(f'{d}/records.tsv')}
    g = rows(f'{d}/gfa2vcf.tsv')[0]
    m = re.search(r'replaced (\d+) site', open(f'{d}/gfa2vcf.log').read())
    vw = rows(f'{d}/vcfwave.tsv')
    assert len(vw) == 2 and all(v[2] == '0' for v in vw), vw
    iw = [v for v in vw if v[3].startswith('impg')][0]
    st = {(r[0], r[1]): r for r in rows(f'{d}/strict/strict.tsv') if r[0] in ('strict', 'ti')}
    site = [r for r in rows(f'{d}/site.recall.tsv')[1:] if r[2] == '380000-500000']
    tp, tr = sum(int(r[5]) for r in site), sum(int(r[4]) for r in site)
    summ.append([L, m.group(1) if m else '0', rec['records'], rec['LV0'], rec['longest_LV0_allele'], g[1], g[2], iw[0], iw[1],
                 st['strict', 'snv'][2], st['strict', 'snv'][4], st['strict', 'indel'][2], st['strict', 'indel'][4],
                 st['ti', 'all'][7], st['ti', 'all'][6], f'{tp / tr:.4f} ({tp}/{tr})'])
    chrv = {(r[1], r[2]): r for r in rows(f'{d}/hap.tsv')}
    for r in site:
        c = chrv['ti', r[1]]
        hap.append([L, r[1], c[8], c[7], r[8], r[9]])
with open(f'{O}/summary.tsv', 'w') as f:
    print('max_allele_length\tsites_replaced\trecords\tLV0_records\tlongest_LV0_allele\tgfa2vcf_s\tgfa2vcf_maxrss_kb\timpg_vcfwave_s\timpg_vcfwave_maxrss_kb'
          '\tstrict_snv_impg\tstrict_snv_shared_pggb\tstrict_indel_impg\tstrict_indel_shared_pggb\tchrV_ti_recall\tchrV_ti_precision\trecall_380_500kb_all', file=f)
    for r in summ: print('\t'.join(r), file=f)
with open(f'{O}/hap.tsv', 'w') as f:
    print('max_allele_length\thaplotype\tchrV_recall\tchrV_precision\trecall_380_500kb\tprecision_380_500kb', file=f)
    for r in hap: print('\t'.join(r), file=f)
