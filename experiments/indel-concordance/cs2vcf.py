#!/usr/bin/env python3
"""Variants of one haplotype from its minimap2 alignments to the reference (PAF with cs tags, target = reference).
Usage: cs2vcf.py REF.fa IN.paf HAP OUT_PREFIX
Uses primary alignments only (tp:A:P). Reference positions covered by two or more alignments of the haplotype are left
out: OUT_PREFIX.bed holds the positions covered by exactly one alignment, OUT_PREFIX.vcf the SNVs and indels (VCF
anchored form, GT 1) inside them. Prints alignments used, covered bp, bp covered more than once, and variants by type."""
import sys, re, collections
ref_fa, paf, hap, pre = sys.argv[1:5]
seq, name = {}, None
for l in open(ref_fa):
    if l.startswith('>'): name = l[1:].split()[0]; seq[name] = []
    else: seq[name].append(l.strip())
seq = {k: ''.join(v).upper() for k, v in seq.items()}
alns, var = [], []
for l in open(paf):
    f = l.rstrip('\n').split('\t')
    tags = dict(t.split(':', 2)[::2] for t in f[12:])
    if tags.get('tp') != 'P': continue
    if 'cs' not in tags: sys.exit(f'{paf}: alignment without cs tag')
    tn, ts, te = f[5], int(f[7]), int(f[8])
    if tn not in seq: sys.exit(f'{paf}: target {tn} not in {ref_fa}')
    alns.append((tn, ts, te)); t = ts
    for op, val in re.findall(r'([:*+\-~])([0-9a-z]+)', tags['cs']):
        if op == ':': t += int(val)
        elif op == '*': var.append((tn, t + 1, val[0].upper(), val[1].upper())); t += 1
        elif op == '+': var.append((tn, t, seq[tn][t - 1], seq[tn][t - 1] + val.upper()))
        elif op == '-': var.append((tn, t, seq[tn][t - 1] + val.upper(), seq[tn][t - 1])); t += len(val)
        else: sys.exit(f'{paf}: cs op ~ (introns) not expected')
    if t != te: sys.exit(f'{paf}: cs walks to {t}, PAF target end is {te}')
depth = collections.defaultdict(collections.Counter)
for tn, a, b in alns: depth[tn][a] += 1; depth[tn][b] -= 1
single, multi = [], 0
for tn, ev in depth.items():
    d, last = 0, None
    for p in sorted(ev):
        if last is not None and d == 1:
            if single and single[-1][0] == tn and single[-1][2] == last: single[-1][2] = p
            else: single.append([tn, last, p])
        elif last is not None and d > 1: multi += p - last
        d += ev[p]; last = p
import bisect
starts = [s[1] for s in single]
def inside(tn, p, n):  # 1-based VCF POS, REF length n
    i = bisect.bisect_right(starts, p - 1) - 1
    return i >= 0 and single[i][0] == tn and single[i][1] <= p - 1 and p - 1 + n <= single[i][2]
kept = sorted({v for v in var if inside(v[0], v[1], len(v[2]))}, key=lambda v: (v[0], v[1], v[2], v[3]))
with open(f'{pre}.bed', 'w') as o:
    for tn, a, b in single: o.write(f'{tn}\t{a}\t{b}\n')
with open(f'{pre}.vcf', 'w') as o:
    o.write('##fileformat=VCFv4.2\n')
    for k, v in seq.items(): o.write(f'##contig=<ID={k},length={len(v)}>\n')
    o.write(f'##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{hap}\n')
    for tn, p, r, a in kept: o.write(f'{tn}\t{p}\t.\t{r}\t{a}\t.\tPASS\t.\tGT\t1\n')
c = collections.Counter('snv' if len(r) == len(a) else 'ins' if len(a) > len(r) else 'del' for _, _, r, a in kept)
print(f'{hap}\talignments {len(alns)}\tsingle_bp {sum(b - a for _, a, b in single)}\tmulti_bp {multi}\tvariants {len(var)}\tkept {len(kept)}\t{dict(c)}')
