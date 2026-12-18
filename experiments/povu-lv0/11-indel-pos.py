"""INS/DEL records of a povu VCF whose POS and REF equal vg's record for the same site ID (exact ID, single-record sites).
Usage: 11-indel-pos.py POVU.vcf VG.vcf LABEL"""
import sys, re
from collections import Counter
def read(path):
    out, n = {}, Counter()
    for l in open(path):
        if l[0] == '#': continue
        c = l.split('\t', 8); n[c[2]] += 1; out[c[2]] = (c[1], c[3], c[4], c[7])
    return {k: v for k, v in out.items() if n[k] == 1}
p, v = read(sys.argv[1]), read(sys.argv[2])
ind = {k: x for k, x in p.items() if re.search(r'VARTYPE=(INS|DEL)', x[3])}
both = [k for k in ind if k in v]
same = sum(ind[k][:2] == v[k][:2] for k in both)
alts = sum(ind[k][:3] == v[k][:3] for k in both)
print(f"{sys.argv[3]}\tINS/DEL records {len(ind)}, with a vg record of the same ID {len(both)}, same POS and REF {same}, same POS, REF and ALT {alts}")
