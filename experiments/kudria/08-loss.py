#!/usr/bin/env python3
"""Where S. kudriavzevii bp disappear: same-chromosome aligned fraction of S288C#0 (12,242,942 bp = the 129 tiles) to CR85#0, IFO1802#0, ZP591#0
and CBS432#0, from records in either direction (S288C#0 as query, or as target with the S288C#0 interval taken from target columns).
Usage: 08-loss.py OUT_TSV NAME=PAF...
Columns: frac_qS288C = only records with S288C#0 as query (the definition of syng-species/01-divergence.py),
frac_tS288C = only records with S288C#0 as target, frac_both = union of the two. records = S288C#0-haplotype records of both directions, any chromosome."""
import sys, re, collections, datetime
def log(m): print(f"[{datetime.datetime.now().isoformat(timespec='seconds')}] {m}", file=sys.stderr, flush=True)
out = sys.argv[1]; sets = [a.split("=", 1) for a in sys.argv[2:]]
HAPS = ("CR85#0", "IFO1802#0", "ZP591#0", "CBS432#0"); TOT = 12242942
hap = lambda s: "#".join(s.split("#")[:2]); chrom = lambda s: re.sub(r"_\d+$", "", s.split("#")[2])
def ulen(iv):
    s = 0; ce = -1; cs = None
    for a, b in sorted(iv):
        if a > ce:
            if cs is not None: s += ce - cs
            cs, ce = a, b
        else: ce = max(ce, b)
    return s + (ce - cs if cs is not None else 0)
o = open(out, "w"); o.write("set\tpaf\thaplotype\trecords\tfrac_qS288C\tfrac_tS288C\tfrac_both\n")
for name, paf in sets:
    Q = collections.defaultdict(list); T = collections.defaultdict(list); n = collections.Counter()
    for l in open(paf):
        f = l.split("\t", 9)
        hq, ht = hap(f[0]), hap(f[5])
        if hq == "S288C#0" and ht in HAPS:
            n[ht] += 1
            if chrom(f[0]) == chrom(f[5]): Q[ht].append((f[0], int(f[2]), int(f[3])))
        elif ht == "S288C#0" and hq in HAPS:
            n[hq] += 1
            if chrom(f[0]) == chrom(f[5]): T[hq].append((f[5], int(f[7]), int(f[8])))
    for h in HAPS:
        def frac(recs):
            by = collections.defaultdict(list)
            for s, a, b in recs: by[s].append((a, b))
            return sum(ulen(v) for v in by.values()) / TOT
        row = f"{name}\t{paf}\t{h}\t{n[h]}\t{frac(Q[h]):.4f}\t{frac(T[h]):.4f}\t{frac(Q[h] + T[h]):.4f}"; o.write(row + "\n"); log(row)
log("done")
