"""C++ povu gfa2vcf VCF against the Rust native VCF and vg deconstruct: records, IDs, ES sites, types, sites shared (07-compare.py keys).
Usage: 10-cpp-compare.py CPP.vcf RUST.vcf VG.vcf"""
import re, sys
from collections import Counter
flip = {'>': '<', '<': '>'}
def key(i):
    t = re.findall(r'[<>][^<>_]+', i.split('_')[0]); a, b = t[0], t[1]
    return min((a, b), (flip[b[0]] + b[1:], flip[a[0]] + a[1:]))
def read(path):
    r = [l.rstrip('\n').split('\t') for l in open(path) if l[0] != '#']
    info = [dict(x.split('=', 1) for x in c[7].split(';') if '=' in x) for c in r]
    return r, info
for name, path in zip(['cpp', 'rust', 'vg'], sys.argv[1:4]):
    r, info = read(path)
    ids = Counter(c[2] for c in r)
    es = {key(i['ES']) for i in info if 'ES' in i}
    print(f"{name}\trecords {len(r)}\tdistinct IDs {len(ids)}\tIDs on >1 record {sum(n > 1 for n in ids.values())}\t"
          f"ES sites {len(es)}\tLV=0 {sum(i.get('LV') == '0' for i in info)}\tVARTYPE {dict(Counter(i.get('VARTYPE', '-') for i in info))}\t"
          f"TANGLED=T {sum(i.get('TANGLED') == 'T' for i in info)}\tAC all 0 {sum(all(a == '0' for a in i['AC'].split(',')) for i in info)}")
cr, ci = read(sys.argv[1]); rr, ri = read(sys.argv[2]); vr, vi = read(sys.argv[3])
ck, ces = {key(c[2]) for c in cr}, {key(i['ES']) for i in ci}
rk, vk = {key(c[2]) for c in rr}, {key(c[2]) for c in vr}
print(f"cpp record IDs that are vg sites {len(ck & vk)} of {len(ck)}\tcpp ES that are vg sites {len(ces & vk)} of {len(ces)}\t"
      f"cpp ES that are rust sites {len(ces & rk)} of {len(ces)}\tcpp record IDs that are rust sites {len(ck & rk)}\trust sites {len(rk)}, vg {len(vk)}")
