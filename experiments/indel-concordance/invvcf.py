#!/usr/bin/env python3
"""How a VCF (impg gfa2vcf or vg deconstruct, AT field) shows an inversion: records overlapping the 1-based REF window START-END,
and among them records with an inverted allele, an ALT traversal that steps a node of the REF traversal in the opposite
orientation. Per VCF: records, LV=0 records, records with an inverted allele, inverted-allele records at LV=0, largest of them
(POS+REF bp), samples carrying an inverted allele. Usage: invvcf.py START END VCF... > tsv"""
import re, sys, collections
s0, e0 = int(sys.argv[1]), int(sys.argv[2])
print('vcf\trecords\tlv0\tinv_records\tinv_lv0\tinv_max\tinv_samples')
for f in sys.argv[3:]:
    n = z = ni = nz = 0; best = (0, 0); smp = collections.Counter(); names = []
    for l in open(f):
        if l.startswith('#CHROM'): names = l.rstrip('\n').split('\t')[9:]
        if l[0] == '#': continue
        c = l.rstrip('\n').split('\t'); pos, ref = int(c[1]), len(c[3])
        if pos > e0 or pos + ref - 1 < s0: continue
        m = re.search(r'(?:^|;)LV=(\d+)', c[7]); lv = int(m.group(1)) if m else 0
        at = re.search(r'(?:^|;)AT=([^;]+)', c[7])
        if not at: sys.exit(f'invvcf: {f} record at {pos} has no AT')
        trav = [dict((x[1:], x[0]) for x in re.findall(r'[<>]\d+', t)) for t in at.group(1).split(',')]
        inv = {i for i, t in enumerate(trav[1:], 1) if any(k in trav[0] and trav[0][k] != o for k, o in t.items())}
        n += 1; z += lv == 0
        if not inv: continue
        ni += 1; nz += lv == 0
        if lv == 0 and ref > best[1]: best = (pos, ref)
        for name, gt in zip(names, c[9:]):
            if any(a.isdigit() and int(a) in inv for a in re.split(r'[|/]', gt.split(':')[0])): smp[name] += 1
    print(f'{f}\t{n}\t{z}\t{ni}\t{nz}\t{best[0]}+{best[1]}\t' + ','.join(f'{k}:{v}' for k, v in smp.most_common()))
