#!/usr/bin/env python3
"""Split a multi-sample VCF (one ALT per record) into one haploid VCF per haplotype. Usage: hapvcf.py IN.vcf PHASES OUTDIR
PHASES: sample=HAP1,HAP2,... per sample, ';'-separated: the haplotype of each GT phase, in order (a sample not listed has
one phase, haplotype SAMPLE#0); a lone '.' means every phase missing. Phases of one haplotype (contigs of a fragmented assembly) are merged: the haplotype
takes their one non-missing allele; phases with different non-missing alleles make the record a conflict for that
haplotype, which is dropped and counted. Records whose ALT equals REF are dropped and counted. Writes OUTDIR/HAP.vcf with the records whose allele is ALT (GT 1) and prints,
per haplotype, records ALT, REF, missing and conflict."""
import sys, os, collections
vcf, spec, out = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(out, exist_ok=True)
phases = {s: h.split(',') for s, h in (x.split('=') for x in spec.split(';') if x)}
head, samples, fh, cnt = [], None, {}, collections.defaultdict(collections.Counter)
for l in open(vcf):
    if l.startswith('##'):
        if l.startswith(('##fileformat', '##contig')): head.append(l)
        continue
    if l.startswith('#'):
        samples = l.rstrip('\n').split('\t')[9:]; continue
    f = l.rstrip('\n').split('\t')
    if ',' in f[4]: sys.exit(f'{vcf}: multi-allelic record at {f[1]}, split it first')
    if f[8].split(':')[0] != 'GT': sys.exit(f'{vcf}: FORMAT {f[8]} does not start with GT at {f[1]}')
    if f[3].upper() == f[4].upper():  # povu can write an ALT equal to REF (two graph walks, one sequence)
        cnt['all']['alt_equal_ref'] += 1; continue
    per = collections.defaultdict(set)
    for s, g in zip(samples, f[9:]):
        al = g.split(':')[0].replace('/', '|').split('|')
        hs = phases.get(s, [f'{s}#0'] * len(al))
        if al == ['.']: al = ['.'] * len(hs)  # povu writes one '.' for a sample whose phases are all missing
        if len(hs) != len(al): sys.exit(f'{vcf}: sample {s} has {len(al)} phases at {f[1]}, PHASES gives {len(hs)}')
        for h, a in zip(hs, al):
            per[h]  # every haplotype is seen
            if a != '.': per[h].add(a)
    for h, al in per.items():
        if not al: cnt[h]['missing'] += 1; continue
        if len(al) > 1: cnt[h]['conflict'] += 1; continue
        a = al.pop()
        if a == '0': cnt[h]['ref'] += 1; continue
        cnt[h]['alt'] += 1
        if h not in fh:
            fh[h] = open(f'{out}/{h}.vcf', 'w')
            fh[h].writelines(head + ['##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n', f'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{h}\n'])
        fh[h].write('\t'.join(f[:5] + ['.', 'PASS', '.', 'GT', '1']) + '\n')
print(f'records with ALT equal to REF, dropped: {cnt["all"]["alt_equal_ref"]}', file=sys.stderr)
print('haplotype\talt\tref\tmissing\tconflict')
for h in sorted(h for h in cnt if h != 'all'): print(f'{h}\t{cnt[h]["alt"]}\t{cnt[h]["ref"]}\t{cnt[h]["missing"]}\t{cnt[h]["conflict"]}')
