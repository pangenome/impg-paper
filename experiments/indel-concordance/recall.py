#!/usr/bin/env python3
"""Why minimap2 variants found with one impg VCF are missed with another: for each truth variant that is a TP in OLD_EVAL
and a FN in NEW_EVAL (rtg vcfeval ti.<haplotype> directories), classify the impg records of RAW.vcf (multi-allelic,
before vcfwave) at its position, LV=0 and deeper, for that haplotype (PHASES as hapvcf.py).
Usage: recall.py OLD_EVAL NEW_EVAL RAW.vcf PHASES NEW_HAPDIR [LONG=1000]
NEW_HAPDIR/impg/<haplotype>.vcf: the strict haploid calls that were scored. Classes, first that applies:
  in the scored calls: the same POS/REF/ALT is in NEW_HAPDIR (vcfeval FN for another reason);
  no LV=0 record: no LV=0 record covers the position;
  2+ LV=0 ALT records: two LV=0 records that overlap there both carry an ALT of the haplotype;
  LV=0 missing, nested ALT, crossing: the haplotype is missing in every covering LV=0 record, a deeper record carries its
    ALT, and a record where the haplotype is called overlaps a covering LV=0 record without either enclosing the other;
  LV=0 missing, nested ALT: the same without such a crossing record;
  LV=0 missing: missing in every covering LV=0 record, no deeper ALT;
  LV=0 REF: the haplotype has the REF allele in a covering LV=0 record;
  LV=0 ALT, long, in a long scored call: its LV=0 allele is longer than LONG bp and a scored call of the haplotype
    longer than LONG bp (vcfwave left a long deletion or insertion) covers the position;
  LV=0 ALT, long: its LV=0 ALT or REF allele is longer than LONG bp (the variant must come from vcfwave of that allele);
  LV=0 ALT, short: otherwise."""
import sys, gzip, collections, bisect
old, new, raw, spec, hapdir = sys.argv[1:6]; LONG = int(sys.argv[6]) if len(sys.argv) > 6 else 1000
phases = {s: h.split(',') for s, h in (x.split('=') for x in spec.split(';') if x)}
def vcfkeys(p):
    op = gzip.open if p.endswith('.gz') else open
    return {(int(f[1]), f[3], f[4]) for f in (l.split('\t', 6) for l in op(p, 'rt') if l[0] != '#')}
# raw records: (start, end, lv, {hap: allele}) with allele '.', '0' or the ALT length
recs = []
for l in open(raw):
    if l.startswith('##'): continue
    f = l.rstrip('\n').split('\t')
    if l[0] == '#': samples = f[9:]; continue
    lv = int(next(x[3:] for x in f[7].split(';') if x.startswith('LV=')))
    alts = f[4].split(','); per = collections.defaultdict(set)
    for s, g in zip(samples, f[9:]):
        al = g.split(':')[0].replace('/', '|').split('|'); hs = phases.get(s, [f'{s}#0'] * len(al))
        if al == ['.']: al = ['.'] * len(hs)
        for h, a in zip(hs, al):
            per[h]
            if a != '.': per[h].add(a)
    hal = {h: ('.' if not a else '0' if a == {'0'} else max(len(alts[int(x) - 1]) for x in a if x != '0')) for h, a in per.items()}
    recs.append((int(f[1]), int(f[1]) + len(f[3]) - 1, lv, len(f[3]), hal))
recs.sort(); starts = [r[0] for r in recs]; maxlen = max(r[1] - r[0] for r in recs) + 1
CL = ['in the scored calls', 'no LV=0 record', '2+ LV=0 ALT records', 'LV=0 missing, nested ALT, crossing', 'LV=0 missing, nested ALT', 'LV=0 missing',
      'LV=0 REF', 'LV=0 ALT, long, in a long scored call', 'LV=0 ALT, long', 'LV=0 ALT, short']
cnt = collections.Counter(); tot = collections.Counter()
import os
for d in sorted(os.listdir(new)):
    if not d.startswith('ti.'): continue
    h = d[3:]
    lost = vcfkeys(f'{old}/{d}/tp-baseline.vcf.gz') & vcfkeys(f'{new}/{d}/fn.vcf.gz')
    scored = vcfkeys(f'{hapdir}/impg/{h}.vcf') if os.path.exists(f'{hapdir}/impg/{h}.vcf') else set()
    longcalls = [(p, p + len(r) - 1) for p, r, a in scored if max(len(r), len(a)) > LONG]
    for pos, r, a in lost:
        t = 'snv' if len(r) == len(a) == 1 else 'indel' if len(r) != len(a) else 'other'
        i = bisect.bisect_right(starts, pos)
        cov = [x for x in recs[bisect.bisect_left(starts, pos - maxlen):i] if x[0] <= pos <= x[1] or (x[0] == pos)]
        top = [x for x in cov if x[2] == 0]; deep = [x for x in cov if x[2] > 0]
        alt0 = [x for x in top if x[4].get(h, '.') not in ('.', '0')]
        if (pos, r, a) in scored: c = 0
        elif not top: c = 1
        elif len(alt0) > 1: c = 2
        elif all(x[4].get(h, '.') == '.' for x in top):
            if any(x[4].get(h, '.') not in ('.', '0') for x in deep):
                near = recs[bisect.bisect_left(starts, min(t[0] for t in top) - maxlen):bisect.bisect_right(starts, max(t[1] for t in top))]
                cross = any(x[4].get(h, '.') != '.' and ((x[0] < t[0] <= x[1] < t[1]) or (t[0] < x[0] <= t[1] < x[1])) for t in top for x in near)
                c = 3 if cross else 4
            else: c = 5
        elif not alt0: c = 6
        elif max(alt0[0][3], alt0[0][4][h]) > LONG: c = 7 if any(b <= pos <= e for b, e in longcalls) else 8
        else: c = 9
        cnt[(t, CL[c])] += 1; tot[t] += 1
print('type\tclass\tlost_truth_variants\tfraction')
for t in ('snv', 'indel', 'other'):
    for c in CL:
        if cnt[(t, c)]: print(f'{t}\t{c}\t{cnt[(t, c)]}\t{cnt[(t, c)] / tot[t]:.3f}')
    print(f'{t}\ttotal\t{tot[t]}\t1.000')
