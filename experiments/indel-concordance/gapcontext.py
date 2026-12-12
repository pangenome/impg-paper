#!/usr/bin/env python3
"""Show one gap-pair site in the FastGA alignment, the seqwish graph VCF, the smoothed graph VCF and minimap2.
Usage: gapcontext.py PAF REF_PATH HAP POS SEQWISH_HAPDIR HAPDIR TRUTHDIR [FLANK]
PAF: the indels of the FastGA alignments between REF_PATH and the haplotype's contigs within FLANK bp (default 12), as
(reference anchor position, kind, size); then each VCF's records of the haplotype within FLANK bp."""
import sys, re
paf, refp, hap, pos = sys.argv[1:5]; pos = int(pos); SH, H, T = sys.argv[5:8]; fl = int(sys.argv[8]) if len(sys.argv) > 8 else 12
out = []
for l in open(paf):
    f = l.rstrip('\n').split('\t'); q, t = f[0], f[5]
    other = t if q == refp else q if t == refp else None
    if other is None or '#'.join(other.split('#')[:2]) != hap: continue
    cg = next(x[5:] for x in f[12:] if x.startswith('cg:Z:')); ref_is_t = t == refp
    rpos, step = (int(f[7]), 1) if ref_is_t else (int(f[2]), 1) if f[4] == '+' else (int(f[3]), -1)
    for n, op in re.findall(r'(\d+)([=XIDM])', cg):
        n = int(n); hap_ins = (op == 'I') if ref_is_t else (op == 'D')
        if op in 'ID':
            p = rpos if step == 1 else rpos - (0 if hap_ins else n)
            if abs(p - pos) <= fl: out.append(f'{p}:{"ins" if hap_ins else "del"}{n}')
        elif op == 'X':
            for i in range(n):
                p = rpos + step * i + (1 if step == 1 else 0)
                if abs(p - pos) <= fl: out.append(f'{p}:X')
        if (op in '=XMD') if ref_is_t else (op in '=XMI'): rpos += step * n
print(f'{hap} POS {pos}\n  FastGA   {" ".join(sorted(out, key=lambda x: int(x.split(":")[0])))}')
for name, p in (('seqwish', f'{SH}/impg/{hap}.vcf'), ('smoothed', f'{H}/impg/{hap}.vcf'), ('minimap2', f'{T}/{hap}.vcf')):
    rec = [(int(f[1]), f[3], f[4]) for f in (l.split('\t', 6) for l in open(p) if l[0] != '#') if abs(int(f[1]) - pos) <= fl]
    print(f'  {name:8s} ' + ' '.join(f'{q}:{r}>{a}' for q, r, a in rec))
