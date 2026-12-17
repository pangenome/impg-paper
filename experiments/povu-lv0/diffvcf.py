#!/usr/bin/env python3
"""Records that differ between two povu VCFs (whole line), and whether each lies on a reference span where the two
candidate sets (lv0probe cands.tsv without and with the fix rule) differ.
Usage: diffvcf.py base.vcf fix.vcf base.cands.tsv fix.cands.tsv out_prefix keep|ignore (LV, PS fields) ; writes out_prefix.diff.tsv, prints a summary"""
import sys, bisect
bv, fv, bc, fc, out, nest = sys.argv[1:7]
def recs(f):
    r = {}
    for l in open(f):
        if l[0] == '#': continue
        x = l.rstrip('\n').split('\t')
        lv = next((kv[3:] for kv in x[7].split(';') if kv.startswith('LV=')), '?')
        if nest == 'ignore':  # compare records without their nesting fields LV and PS
            x[7] = ';'.join(kv for kv in x[7].split(';') if not kv.startswith(('LV=', 'PS=')))
        r['\t'.join(x)] = (int(x[1]), int(x[1]) + len(x[3]) - 1, x[2], lv)
    return r
def cands(f):
    with open(f) as h:
        next(h)
        return {tuple(l.split('\t')[:5]) for l in h}
B, F = recs(bv), recs(fv)
cb, cf = cands(bc), cands(fc)
ch = sorted((int(c[3]), int(c[4])) for c in cb ^ cf)
print(f"records base {len(B)}, fix {len(F)}, only base {len(set(B)-set(F))}, only fix {len(set(F)-set(B))}, same {len(set(B)&set(F))}")
print(f"candidates base {len(cb)}, fix {len(cf)}, only base {len(cb-cf)}, only fix {len(cf-cb)}")
# a record is explained when its span overlaps the span of a candidate present in only one set
starts = [s for s, e in ch]; maxend = []
m = 0
for s, e in ch: m = max(m, e); maxend.append(m)
def explained(a, b):
    i = bisect.bisect_right(starts, b) - 1
    return i >= 0 and maxend[i] >= a  # some changed candidate starting at or before b ends at or after a
n = {'base': [0, 0], 'fix': [0, 0]}
with open(out + '.diff.tsv', 'w') as o:
    o.write('set\tpos\tend\tid\tlv\toverlaps_changed_candidate\n')
    for name, R, other in (('base', B, F), ('fix', F, B)):
        for l, (a, b, i, lv) in R.items():
            if l in other: continue
            e = explained(a, b); n[name][e] += 1
            o.write(f"{name}\t{a}\t{b}\t{i}\t{lv}\t{int(e)}\n")
for k, (no, yes) in n.items(): print(f"only {k}: {yes} on a changed-candidate span, {no} not")
