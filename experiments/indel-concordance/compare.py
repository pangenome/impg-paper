#!/usr/bin/env python3
"""Site-level comparison of two VCFs split to one ALT per record. Usage: compare.py A.vcf B.vcf PREFIX
Key = (POS, REF, ALT) on the one reference path (CHROM ignored, both VCFs are on S288C#0#chrV).
Type: snv (1 bp REF and ALT), indel (REF and ALT share the first base and one of them is 1 bp, the VCF anchored form),
other (everything else: MNPs, complex and unanchored length-changing alleles). Indels also by size: 1, 2-5, 6-20, 21-50, >50.
Writes PREFIX.tsv (per type: records in A, in B, shared, only A, only B, shared fraction of each) and
PREFIX.only_a.tsv, PREFIX.only_b.tsv (POS REF ALT type size of the records found in one VCF only)."""
import sys
def typ(r, a):
    if len(r) == len(a) == 1: return 'snv', 0
    if r[0] == a[0] and 1 in (len(r), len(a)):
        n = abs(len(r) - len(a))
        return 'indel', n
    return 'other', 0
def size_bin(n): return '1' if n == 1 else '2-5' if n <= 5 else '6-20' if n <= 20 else '21-50' if n <= 50 else '>50'
def load(p):
    k = set()
    for l in open(p):
        if l.startswith('#'): continue
        f = l.split('\t', 6)
        if ',' in f[4]: sys.exit(f'{p}: multi-allelic record at {f[0]}:{f[1]}, split it first')
        if f[4] in ('*', '.'): continue
        k.add((int(f[1]), f[3].upper(), f[4].upper()))
    return k
def main():
    a, b, pre = load(sys.argv[1]), load(sys.argv[2]), sys.argv[3]
    cls = lambda k: typ(k[1], k[2])
    rows = [('all', lambda k: True), ('snv', lambda k: cls(k)[0] == 'snv'), ('indel', lambda k: cls(k)[0] == 'indel')]
    rows += [(f'indel_{s}', (lambda s: lambda k: cls(k)[0] == 'indel' and size_bin(cls(k)[1]) == s)(s)) for s in ('1', '2-5', '6-20', '21-50', '>50')]
    rows += [('other', lambda k: cls(k)[0] == 'other')]
    with open(f'{pre}.tsv', 'w') as o:
        o.write('type\ta_records\tb_records\tshared\tonly_a\tonly_b\tshared_of_a\tshared_of_b\n')
        for name, f in rows:
            x = {k for k in a if f(k)}; y = {k for k in b if f(k)}; s = len(x & y)
            o.write(f'{name}\t{len(x)}\t{len(y)}\t{s}\t{len(x) - s}\t{len(y) - s}\t{s / len(x) if x else 0:.4f}\t{s / len(y) if y else 0:.4f}\n')
    for suf, only in (('only_a', a - b), ('only_b', b - a)):
        with open(f'{pre}.{suf}.tsv', 'w') as o:
            for k in sorted(only):
                t, n = cls(k); o.write(f'{k[0]}\t{k[1]}\t{k[2]}\t{t}\t{n}\n')
    print(open(f'{pre}.tsv').read(), end='')
if __name__ == '__main__': main()
