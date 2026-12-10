#!/usr/bin/env python3
"""Write the SGD R64 repeat features as FASTA (one record per feature) and BED (R64 coordinates).
Usage: features.py SGD_GFF_GZ OUT_FASTA OUT_BED
Classes: Ty (LTR_retrotransposon), LTR (long_terminal_repeat), Y_prime, X (X_element, X_element_combinatorial_repeat),
telomeric_repeat, tRNA (tRNA_gene). Record name: CLASS|NAME|chrom:start-end (0-based, half-open)."""
import sys, gzip, re, time, urllib.parse
log = lambda m: print(f"[{time.strftime('%F %T %Z')}] {m}", file=sys.stderr, flush=True)
gff, ofa, obed = sys.argv[1:4]
CLASS = {"LTR_retrotransposon": "Ty", "long_terminal_repeat": "LTR", "Y_prime_element": "Y_prime", "X_element": "X",
         "X_element_combinatorial_repeat": "X", "telomeric_repeat": "telomeric_repeat", "tRNA_gene": "tRNA"}
feats, seq, name, in_fa = set(), {}, None, False
for line in gzip.open(gff, "rt"):
    if line.startswith("##FASTA"): in_fa = True; continue
    if in_fa:
        if line.startswith(">"): name = line[1:].split()[0]; seq[name] = []
        else: seq[name].append(line.strip().upper())
        continue
    c = line.rstrip("\n").split("\t")
    if line.startswith("#") or len(c) != 9 or c[2] not in CLASS: continue
    nm = urllib.parse.unquote(re.search(r"Name=([^;]+)", c[8]).group(1))
    feats.add((c[0], int(c[3]) - 1, int(c[4]), CLASS[c[2]], nm))
seq = {k: "".join(v) for k, v in seq.items()}
n = {}
with open(ofa, "w") as fa, open(obed, "w") as bed:
    for ch, s, e, cls, nm in sorted(feats):
        fa.write(f">{cls}|{nm}|{ch}:{s}-{e}\n{seq[ch][s:e]}\n")
        bed.write(f"{ch}\t{s}\t{e}\t{cls}\t{nm}\n")
        n[cls] = n.get(cls, 0) + 1
log(f"R64 sequences {len(seq)}, features per class {n}")
