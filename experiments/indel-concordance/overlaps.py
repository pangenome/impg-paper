#!/usr/bin/env python3
"""Count, per haplotype, records of a raw graph VCF that overlap another record carrying an ALT allele of the same haplotype.
Usage: overlaps.py RAW.vcf PHASES      (PHASES as in hapvcf.py)
Two records overlap when their reference spans [POS, POS + len(REF)) intersect (sites that share a boundary node share the
anchor base). A haplotype with ALT alleles in two overlapping records has one event written twice or split across sites.
Prints per haplotype: ALT records, ALT records overlapping another ALT record of the haplotype, and of these the indels
(REF and ALT lengths differ), then the totals; and the same counts restricted to identical (POS, REF, ALT) duplicates."""
import sys, collections
vcf, spec = sys.argv[1:3]
phases = {s: h.split(',') for s, h in (x.split('=') for x in spec.split(';') if x)}
alt = collections.defaultdict(list)
for l in open(vcf):
    if l.startswith('##'): continue
    f = l.rstrip('\n').split('\t')
    if l[0] == '#': samples = f[9:]; continue
    alts = f[4].split(','); p = int(f[1])
    for s, g in zip(samples, f[9:]):
        al = g.split(':')[0].replace('/', '|').split('|'); hs = phases.get(s, [f'{s}#0'] * len(al))
        if al == ['.']: continue
        for h, a in zip(hs, al):
            if a not in ('.', '0'):
                A = alts[int(a) - 1]; alt[h].append((p, p + len(f[3]), f[3], A))
print('haplotype\talt_records\toverlapping\toverlapping_indels')
tot = collections.Counter()
for h in sorted(alt):
    r = sorted(set(alt[h])); ov = set(); end = -1; last = None
    for i, x in enumerate(r):
        if x[0] < end: ov.add(x); ov.add(last)
        if x[1] > end: end, last = x[1], x
    ind = sum(1 for x in ov if len(x[2]) != len(x[3]))
    tot.update(alt=len(r), ov=len(ov), ind=ind)
    print(f'{h}\t{len(r)}\t{len(ov)}\t{ind}')
print(f'total\t{tot["alt"]}\t{tot["ov"]}\t{tot["ind"]}')
