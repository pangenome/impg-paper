#!/usr/bin/env python3
"""Compare two VCFs split to one ALT per record. Usage: vcf_compare.py A.vcf B.vcf
Key = CHROM, POS, REF, ALT (a CHROM NAME:START-END becomes NAME and POS + START). Type: snv (1 bp REF and ALT), indel (one side 1 bp), other. Prints per type: records in A,
in B, shared, only A, only B, and the shared fraction of each."""
import re, sys
def load(p):
    k = set()
    for l in open(p):
        if l.startswith('#'): continue
        f = l.split('\t')
        if ',' in f[4]: sys.exit(f'{p}: multi-allelic record at {f[0]}:{f[1]}, split it first')
        m = re.match(r'^(.*):(\d+)-(\d+)$', f[0])  # path NAME:START-END: back to NAME coordinates
        chrom, off = (m.group(1), int(m.group(2))) if m else (f[0], 0)
        k.add((chrom, int(f[1]) + off, f[3].upper(), f[4].upper()))
    return k
t = lambda r: 'snv' if len(r[2]) == len(r[3]) == 1 else 'indel' if 1 in (len(r[2]), len(r[3])) else 'other'
a, b = load(sys.argv[1]), load(sys.argv[2])
print('type\ta_records\tb_records\tshared\tonly_a\tonly_b\tshared_of_a\tshared_of_b')
for ty in ('snv', 'indel', 'other', 'all'):
    x = {r for r in a if ty == 'all' or t(r) == ty}; y = {r for r in b if ty == 'all' or t(r) == ty}; s = len(x & y)
    print(f'{ty}\t{len(x)}\t{len(y)}\t{s}\t{len(x) - s}\t{len(y) - s}\t{s / len(x) if x else 0:.4f}\t{s / len(y) if y else 0:.4f}')
