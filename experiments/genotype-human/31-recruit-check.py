#!/usr/bin/env python3
"""impg recruit output against COSIGT's recruited reads, per region of one sample.
mapped: impg NAME.mapped.fa.gz against samtools/fasta/S/C/R/R.mapped.fasta.gz (records and their order);
unmapped: impg NAME.unmapped.fa.gz against kfilt/S/C/R/R.unmapped.fasta.gz (records as sets: kfilt writes in thread order).
Writes OUT.tsv: region, mapped impg, mapped COSIGT, mapped same order (1/0), unmapped impg, unmapped COSIGT, unmapped common.
Usage: 31-recruit-check.py SAMPLE IMPG_DIR OUT.tsv (lambda01)"""
import gzip, sys, time
W = '/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-human'; R = f'{W}/cosigt-run/results'
s, d, out = sys.argv[1:]
def recs(p):
    l = gzip.open(p, 'rt').read().split('\n'); return [(l[i][1:], l[i + 1]) for i in range(0, len(l) - 1, 2)]
rows = []
for r in (l.strip() for l in open(f'{W}/cosigt-mode/regions.txt')):
    c = r.split('_')[0]
    a, b = recs(f'{d}/{r}.mapped.fa.gz'), recs(f'{R}/samtools/fasta/{s}/{c}/{r}/{r}.mapped.fasta.gz')
    ua, ub = set(recs(f'{d}/{r}.unmapped.fa.gz')), set(recs(f'{R}/kfilt/{s}/{c}/{r}/{r}.unmapped.fasta.gz'))
    rows.append([r, len(a), len(b), int(a == b), len(ua), len(ub), len(ua & ub)])
with open(out, 'w') as o:
    o.write('region\tmapped_impg\tmapped_cosigt\tmapped_same_order\tunmapped_impg\tunmapped_cosigt\tunmapped_common\n')
    for x in rows: o.write('\t'.join(map(str, x)) + '\n')
print(f'[{time.strftime("%FT%T")}] 31-recruit-check {s}: mapped identical in order {sum(x[3] for x in rows)} of {len(rows)} regions ({sum(x[1] for x in rows)} impg, {sum(x[2] for x in rows)} COSIGT reads); '
      f'unmapped identical sets {sum(x[4] == x[5] == x[6] for x in rows)} of {len(rows)} ({sum(x[4] for x in rows)} impg, {sum(x[5] for x in rows)} COSIGT, {sum(x[6] for x in rows)} common)', file=sys.stderr)
