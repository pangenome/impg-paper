#!/usr/bin/env python3
"""Variant counts by type, per ALT allele, unique (POS, REF, ALT). Usage: y4-types.py LABEL VCF [LABEL VCF ...] > tsv
Types as indel-concordance/compare.py (snv, indel = anchored, one side 1 bp), with its 'other' split into
mnp (REF and ALT same length > 1) and complex (the rest); sv = indel or complex with length change > 50 bp."""
import sys, datetime
def log(m): print(f'[{datetime.datetime.now().astimezone():%F %T %Z}] y4-types: {m}', file=sys.stderr)
def typ(r, a):
    if len(r) == len(a) == 1: return 'snv'
    if r[0] == a[0] and 1 in (len(r), len(a)): return 'indel'
    return 'mnp' if len(r) == len(a) else 'complex'
print('label\tvcf\tall\tsnv\tindel\tmnp\tcomplex\tindel_gt50\tcomplex_gt50')
for lab, p in zip(sys.argv[1::2], sys.argv[2::2]):
    k, nrec, skip = set(), 0, 0
    for l in open(p):
        if l.startswith('#'): continue
        f = l.split('\t', 6); nrec += 1
        for a in f[4].split(','):
            if a in ('*', '.') or a.startswith('<'): skip += 1; continue
            k.add((f[0], int(f[1]), f[3].upper(), a.upper()))
    n = dict.fromkeys(('snv', 'indel', 'mnp', 'complex', 'indel_gt50', 'complex_gt50'), 0)
    for _, _, r, a in k:
        t = typ(r, a); n[t] += 1
        if t in ('indel', 'complex') and abs(len(r) - len(a)) > 50: n[t + '_gt50'] += 1
    log(f'{lab} {p}: {nrec} records, {len(k)} unique alleles, {skip} skipped (*, ., symbolic)')
    print('\t'.join(map(str, [lab, p, len(k)] + list(n.values()))))
