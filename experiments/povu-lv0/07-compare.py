"""Site boundaries shared by two VCFs (ID = >start>end, orientation-normalized, _N pass suffix dropped).
Usage: 07-compare.py POVU.vcf VG.vcf LABEL   (prints one TSV line)"""
import re, sys

def sites(path):
    out = {}  # id -> min LV over records
    with open(path) as f:
        for line in f:
            if line[0] == '#':
                continue
            c = line.split('\t', 8)
            t = re.findall(r'([<>])([^<>_]+)', c[2].split('_')[0])
            flip = {'>': '<', '<': '>'}
            a, b = t[0][0] + t[0][1], t[1][0] + t[1][1]
            key = min((a, b), (flip[b[0]] + b[1:], flip[a[0]] + a[1:]))
            lv = int(re.search(r'(?:^|;)LV=(\d+)', c[7]).group(1))
            out[key] = min(lv, out.get(key, lv))
    return out

p, v = sites(sys.argv[1]), sites(sys.argv[2])
p0 = {k for k, l in p.items() if l == 0}
v0 = {k for k, l in v.items() if l == 0}
print(f"{sys.argv[3]} vs vg\tsites {len(p)} / {len(v)}, shared {len(p.keys() & v.keys())}\t"
      f"LV=0 sites {len(p0)} / {len(v0)}, shared LV=0 {len(p0 & v0)}, povu LV=0 in vg at any level {len(p0 & v.keys())}")
