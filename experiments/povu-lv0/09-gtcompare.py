"""Genotypes of a povu VCF against vg deconstruct on the sites both write once (multi-pass sites skipped).
Per sample haplotype (PanSN sample#hap): povu allele = the one non-missing allele of its paths ('.' if none, 'X' if they differ);
alleles compared as node walks between the site boundaries, orientation-normalized. The reference sample is not compared.
Usage: 09-gtcompare.py GRAPH.gfa POVU.vcf VG.vcf LABEL   (prints one TSV line)"""
import re, sys
from collections import Counter
flip = {'>': '<', '<': '>'}
toks = lambda s: re.findall(r'[<>][^<>]+', s)
rev = lambda t: [flip[x[0]] + x[1:] for x in reversed(t)]

def key(i):
    t = toks(i.split('_')[0]); a, b = t[0], t[1]
    k = min((a, b), (flip[b[0]] + b[1:], flip[a[0]] + a[1:]))
    return k, (a, b) != k

paths = [l.split('\t')[1] for l in open(sys.argv[1]) if l.startswith('P\t')]
haps = {}  # sample -> hap of each path in file order
for p in paths:
    f = p.split('#'); haps.setdefault(f[0], []).append(f[1] if len(f) > 2 else '0')

def read(path, povu):
    out, ids = {}, Counter()
    for l in open(path):
        if l[0] == '#':
            if l.startswith('#CHROM'): samples = l.rstrip('\n').split('\t')[9:]
            continue
        c = l.rstrip('\n').split('\t'); (k, flipped) = key(c[2]); ids[k] += 1
        start = toks(c[2])[0]
        at = re.search(r'(?:^|;)AT=([^;]+)', c[7]).group(1).split(',')
        alleles = []
        for a in at:
            t = toks(a)
            t = (t[1:] if t and t[0] == start else t) if povu else t[1:-1]
            alleles.append(' '.join(rev(t) if flipped else t))
        gt = {}
        for s, g in zip(samples, c[9:]):
            calls = re.split(r'[|/]', g)
            if povu:
                per = {}
                for h, x in zip(haps[s], calls):
                    if x != '.': per.setdefault(h, set()).add(alleles[int(x)])
                for h in set(haps[s]):
                    v = per.get(h, set()); gt[(s, h)] = '.' if not v else (v.pop() if len(v) == 1 else 'X')
            else:
                hs = sorted(set(haps[s]), key=int); off = 0 if hs[0] == '0' else 1
                for h in hs:
                    i = int(h) - off; x = calls[i] if i < len(calls) else '.'
                    gt[(s, h)] = '.' if x == '.' else alleles[int(x)]
        out[k] = (alleles[0], gt)
    return {k: v for k, v in out.items() if ids[k] == 1}

p, v = read(sys.argv[2], True), read(sys.argv[3], False)
common = p.keys() & v.keys()
same = an_eq = car_eq = an_p = an_v = 0
for k in common:
    (rp, gp), (rv, gv) = p[k], v[k]
    hs = gv.keys()
    same += all(gp.get(h, '.') == gv[h] for h in hs)
    ap = sum(gp.get(h, '.') not in ('.', 'X') for h in hs); av = sum(gv[h] != '.' for h in hs)
    an_p += ap; an_v += av; an_eq += ap == av
    car = lambda g, r: {h for h in hs if g.get(h, '.') not in ('.', 'X', r)}
    car_eq += car(gp, rp) == car(gv, rv)
print(f"{sys.argv[4]}\tsingle-pass sites in both {len(common)} (povu {len(p)}, vg {len(v)})\tsame GT all haplotypes {same}\t"
      f"same AN {an_eq}\tsame ALT carriers {car_eq}\tsum AN povu {an_p} vg {an_v}")
