#!/usr/bin/env python3
"""Per GT phase (one graph path), keep only its outermost called records: a phase's allele is set to '.' in a record
whose reference span lies inside the span of another record where that phase is not missing (sorted by start, longer
first, then lower LV). Removes the PS and LV header lines and INFO keys, so 01-normalize.sh keeps every record.
Usage: toplevel.py IN.vcf > OUT.vcf   (prints, to stderr, phase alleles kept and masked)"""
import sys
head, recs = [], []
for l in open(sys.argv[1]):
    if l.startswith('##'):
        if not l.startswith(('##INFO=<ID=PS,', '##INFO=<ID=LV,')): head.append(l)
        continue
    f = l.rstrip('\n').split('\t')
    if l[0] == '#': head.append(l); continue
    lv = int(next(x[3:] for x in f[7].split(';') if x.startswith('LV=')))
    f[7] = ';'.join(x for x in f[7].split(';') if not x.startswith(('LV=', 'PS='))) or '.'
    recs.append([int(f[1]), int(f[1]) + len(f[3]) - 1, lv, f])
order = sorted(range(len(recs)), key=lambda i: (recs[i][0], -recs[i][1], recs[i][2]))
ns = len(recs[0][3]) - 9
gts = [[r[3][9 + s].split(':')[0] for s in range(ns)] for r in recs]
nph = [max(len(g[s].replace('/', '|').split('|')) for g in gts) for s in range(ns)]
kept = masked = 0
for s in range(ns):
    for p in range(nph[s]):
        maxend = -1
        for i in order:
            al = gts[i][s].replace('/', '|').split('|')
            if al == ['.']: continue  # every phase missing
            if al[p] == '.': continue
            if recs[i][1] <= maxend:
                al[p] = '.'; masked += 1; gts[i][s] = '|'.join(al)
            else:
                maxend = recs[i][1]; kept += 1
sys.stdout.writelines(head)
for r, g in zip(recs, gts):
    f = r[3]
    for s in range(ns):
        al = g[s].split('|')
        f[9 + s] = '.' if all(a == '.' for a in al) else g[s]
    print('\t'.join(f))
print(f'phase alleles kept {kept}, masked (inside an outer called record of the same phase) {masked}', file=sys.stderr)
