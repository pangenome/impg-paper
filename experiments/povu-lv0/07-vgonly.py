"""vg sites missing from a povu VCF: counts by LV, AC and REF length (same ID normalization as 07-compare.py).
Usage: 07-vgonly.py POVU.vcf VG.vcf OUT.tsv"""
import re, sys
from collections import Counter
flip = {'>': '<', '<': '>'}
def key(i):
    t = re.findall(r'([<>])([^<>_]+)', i.split('_')[0]); a, b = t[0][0] + t[0][1], t[1][0] + t[1][1]
    return min((a, b), (flip[b[0]] + b[1:], flip[a[0]] + a[1:]))
p = {key(l.split('\t', 3)[2]) for l in open(sys.argv[1]) if l[0] != '#'}
out, lv, ac0 = open(sys.argv[3], 'w'), Counter(), 0
for l in open(sys.argv[2]):
    if l[0] == '#': continue
    c = l.split('\t', 9)
    if key(c[2]) in p: continue
    info = dict(x.split('=', 1) for x in c[7].split(';') if '=' in x)
    lv[info['LV']] += 1; ac0 += all(a == '0' for a in info['AC'].split(','))
    out.write(f"{c[1]}\t{c[2]}\t{len(c[3])}\tLV={info['LV']}\tAC={info['AC']}\tNS={info['NS']}\n")
print(f"vg-only records {sum(lv.values())}, by LV {dict(sorted(lv.items()))}, with AC all 0: {ac0}")
