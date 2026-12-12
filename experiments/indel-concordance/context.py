#!/usr/bin/env python3
"""Show one haplotype's records of impg, PGGB and minimap2 around a reference position. Usage: context.py HAPDIR TRUTHDIR REF.fa HAP POS [FLANK]
Prints the reference around POS and, for each source, the records of HAP within FLANK bp (default 15) with their net
length change, so representation differences (same net change, different records) stand out."""
import sys
H, T, ref_fa, hap, pos = sys.argv[1:6]; pos = int(pos); fl = int(sys.argv[6]) if len(sys.argv) > 6 else 15
seq = ''.join(l.strip() for l in open(ref_fa) if not l.startswith('>')).upper()
print(f'{hap} POS {pos} ref {pos - fl}-{pos + fl}: {seq[pos - fl - 1:pos + fl]}')
for name, p in (('impg', f'{H}/impg/{hap}.vcf'), ('pggb', f'{H}/pggb/{hap}.vcf'), ('minimap2', f'{T}/{hap}.vcf')):
    rec = []
    for l in open(p):
        if l[0] == '#': continue
        f = l.split('\t', 6); q = int(f[1])
        if abs(q - pos) <= fl: rec.append((q, f[3], f[4]))
    net = sum(len(a) - len(r) for _, r, a in rec)
    print(f'  {name:8s} net {net:+d}: ' + ' '.join(f'{q}:{r}>{a}' for q, r, a in rec))
