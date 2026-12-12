#!/usr/bin/env python3
"""How many tool-only indels sit where the two povu behaviours act. Usage: bugimpact.py IMPG_RAW.vcf PHASES HAPDIR CLS_IMPG.tsv CLS_PGGB.tsv
double: for an impg-only indel, a carrier haplotype has ALT alleles in two overlapping impg records spanning the indel's
  position (sites sharing a boundary node, one event written twice or split).
missing: for a PGGB-only indel, an impg record spans the position, the carrier haplotype is missing ('.') there, and the
  impg graph aligns the haplotype there (HAPDIR/impg.cov): the haplotype goes around the site through a larger bubble that
  povu does not write. Prints counts per class of classify.py."""
import sys, collections, bisect
vcf, spec, H, ci, cp = sys.argv[1:6]
phases = {s: h.split(',') for s, h in (x.split('=') for x in spec.split(';') if x)}
alt, miss = collections.defaultdict(list), collections.defaultdict(list)
for l in open(vcf):
    if l.startswith('##'): continue
    f = l.rstrip('\n').split('\t')
    if l[0] == '#': samples = f[9:]; continue
    p, e = int(f[1]), int(f[1]) + len(f[3])
    for s, g in zip(samples, f[9:]):
        al = g.split(':')[0].replace('/', '|').split('|'); hs = phases.get(s, [f'{s}#0'] * len(al))
        if al == ['.']: al = ['.'] * len(hs)
        per = collections.defaultdict(set)
        for h, a in zip(hs, al): per[h].add(a)
        for h, a in per.items():
            if a == {'.'}: miss[h].append((p, e))
            elif a - {'.', '0'}: alt[h].append((p, e))
def overl(iv):  # merged spans where two or more intervals overlap
    iv.sort(); out = []; end = -1
    for a, b in iv:
        if a < end: out.append((a, min(b, end)))
        end = max(end, b)
    return out
dbl = {h: overl(v) for h, v in alt.items()}
def hit(iv, p, pad=1):
    return any(a - pad <= p < b + pad for a, b in iv[max(0, bisect.bisect_left(iv, (p - 2000, 0))):bisect.bisect_right(iv, (p + 1, 0))])
cov = {}
for h in alt:
    try: cov[h] = sorted((int(a), int(b)) for _, a, b in (x.split() for x in open(f'{H}/impg.cov/{h}.bed')))
    except FileNotFoundError: cov[h] = []
for name, tsv, iv, need_cov in (('double (impg-only)', ci, dbl, False), ('missing (PGGB-only)', cp, {h: sorted(v) for h, v in miss.items()}, True)):
    c = collections.Counter(); n = collections.Counter()
    for l in list(open(tsv))[1:]:
        f = l.rstrip('\n').split('\t'); p = int(f[0]); n[f[5]] += 1
        hs = [x.split(':')[0] for x in f[6].split(';') if x]
        if any(hit(iv.get(h, []), p) and (not need_cov or hit(cov[h], p, 0)) for h in hs): c[f[5]] += 1
    print(f'{name}: {sum(c.values())} of {sum(n.values())} indels')
    for k in n: print(f'  {k}\t{c[k]} of {n[k]}')
