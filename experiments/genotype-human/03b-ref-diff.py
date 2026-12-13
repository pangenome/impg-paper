#!/usr/bin/env python3
"""Where do the chr1-22 sequences of the 1000 Genomes CRAM reference (GRCh38_full_analysis_set_plus_decoy_hla) differ from
the GENCODE 46 primary assembly the paper realigned to? A read can change place on the primary chromosomes between the two
alignments only through a differing base, the removed ALT/decoy/HLA/EBV sequences, or bwa's pairing and tie breaking.
Prints per chromosome the differing bases (case ignored), how many are N in the 1000G reference only, and how many fall in
a CMRG region +-20 kb (the margin 03-reads.sh realigns).
Usage: 03b-ref-diff.py DECOY.fa REF.fa REGIONS.bed > OUT.tsv"""
import subprocess, sys, time
import numpy as np
dec, ref, bed = sys.argv[1:4]
def log(m): print(f"[{time.strftime('%FT%T%z')}] 03b-ref-diff: {m}", file=sys.stderr, flush=True)
def seq(fa, c):
    s = subprocess.run(['samtools', 'faidx', fa, c], check=True, capture_output=True).stdout.split(b'\n', 1)[1].replace(b'\n', b'').upper()
    return np.frombuffer(s, dtype=np.uint8)
regs = {}
for l in open(bed):
    c, s, e = l.split('\t')[:3]; regs.setdefault(c, []).append((max(0, int(s) - 20000), int(e) + 20000))
print('chrom\tlen_1000g\tlen_gencode\tdiff_bp\tdiff_bp_N_in_1000g_only\tdiff_bp_in_regions_20kb\tdiff_intervals_in_regions')
for i in range(1, 23):
    c = f'chr{i}'; a, b = seq(dec, c), seq(ref, c)
    if len(a) != len(b): raise SystemExit(f'{c}: lengths differ, {len(a)} vs {len(b)}')
    d = a != b; nonly = d & (a == ord('N'))
    pos = np.flatnonzero(d); inreg = np.zeros(len(pos), bool); hits = []
    for s, e in regs.get(c, []):
        m = (pos >= s) & (pos < e); inreg |= m
        if m.any(): hits.append(f'{s + 20000}-{e - 20000}:{int(m.sum())}')
    print(f'{c}\t{len(a)}\t{len(b)}\t{int(d.sum())}\t{int(nonly.sum())}\t{int(inreg.sum())}\t{",".join(hits) or "."}', flush=True)
    log(f'{c}: {int(d.sum())} differing bases, {int(inreg.sum())} in regions +-20 kb')
