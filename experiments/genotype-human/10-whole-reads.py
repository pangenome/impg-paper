#!/usr/bin/env python3
"""Whole-CRAM check, read sets: per CMRG region, the reads COSIGT recruits for HG00438 from the subset realignment
(03-reads.sh) and for HG00438whole from the whole-CRAM realignment (03c-whole.sh), as FASTA headers of its
samtools_fasta_mapped and kfilt_filter_unmapped outputs. Writes one row per region: counts in each, shared, only in the
subset, only in the whole run, for mapped and kfilt reads separately; logs the totals.
Usage: 10-whole-reads.py OUT.tsv"""
import gzip, sys, time
W = '/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-human'; R = f'{W}/cosigt-run/results'
def log(m): print(f"[{time.strftime('%FT%T%z')}] 10-whole-reads: {m}", file=sys.stderr, flush=True)
def names(p):
    with gzip.open(p, 'rt') as f: return {l[1:].split()[0] for l in f if l.startswith('>')}
cols = ['region', 'gene']; tot = {}
for k in ('mapped', 'kfilt'): cols += [f'{k}_subset', f'{k}_whole', f'{k}_shared', f'{k}_only_subset', f'{k}_only_whole']
with open(sys.argv[1], 'w') as o:
    o.write('\t'.join(cols) + '\n')
    for l in open(f'{W}/scripts/resources/cmrgs_refined.hprcy1.bed'):
        c, st, en, g = l.rstrip('\n').split('\t')[:4]; r = f'{c}_{st}_{en}'; row = [r, g]
        for k, sub in (('mapped', 'samtools/fasta'), ('kfilt', 'kfilt')):
            ext = 'mapped' if k == 'mapped' else 'unmapped'
            a = names(f'{R}/{sub}/HG00438/{c}/{r}/{r}.{ext}.fasta.gz'); b = names(f'{R}/{sub}/HG00438whole/{c}/{r}/{r}.{ext}.fasta.gz')
            v = [len(a), len(b), len(a & b), len(a - b), len(b - a)]; row += v
            tot[k] = [x + y for x, y in zip(tot.get(k, [0] * 5), v)]
        o.write('\t'.join(map(str, row)) + '\n')
for k, v in tot.items(): log(f'{k} reads over all regions: subset {v[0]}, whole {v[1]}, shared {v[2]}, only subset {v[3]}, only whole {v[4]}')
