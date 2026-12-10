#!/usr/bin/env python3
"""08-loss.py's metric for every haplotype, not only the four outgroups: same-chromosome aligned fraction of S288C#0 (12,242,942 bp)
to each other haplotype in the PAF, from records in either direction (S288C#0 as query, or as target with the S288C#0 interval taken from target columns).
Usage: 13-loss-all.py OUT_TSV NAME=PAF...
Columns as 08-loss.py: frac_qS288C, frac_tS288C, frac_both (union); records = S288C#0-to-haplotype records of both directions, any chromosome."""
import sys, re, collections, datetime
def log(m): print(f"[{datetime.datetime.now().isoformat(timespec='seconds')}] {m}", file=sys.stderr, flush=True)
TOT = 12242942
hap = lambda s: "#".join(s.split("#")[:2]); chrom = lambda s: re.sub(r"_\d+$", "", s.split("#")[2])
def ulen(by):
    s = 0
    for iv in by.values():
        ce = -1; cs = None
        for a, b in sorted(iv):
            if a > ce:
                if cs is not None: s += ce - cs
                cs, ce = a, b
            else: ce = max(ce, b)
        s += ce - cs if cs is not None else 0
    return s
o = open(sys.argv[1], "w"); o.write("set\tpaf\thaplotype\trecords\tfrac_qS288C\tfrac_tS288C\tfrac_both\n")
for name, paf in (a.split("=", 1) for a in sys.argv[2:]):
    log(f"read {name}: {paf}")
    n = collections.Counter(); Q = collections.defaultdict(lambda: collections.defaultdict(list)); T = collections.defaultdict(lambda: collections.defaultdict(list)); lines = 0
    for l in open(paf):
        lines += 1; f = l.split("\t", 9); hq, ht = hap(f[0]), hap(f[5])
        if hq == "S288C#0" and ht != "S288C#0":
            n[ht] += 1
            if chrom(f[0]) == chrom(f[5]): Q[ht][f[0]].append((int(f[2]), int(f[3])))
        elif ht == "S288C#0" and hq != "S288C#0":
            n[hq] += 1
            if chrom(f[0]) == chrom(f[5]): T[hq][f[5]].append((int(f[7]), int(f[8])))
    log(f"{name}: {lines} records, {sum(n.values())} between S288C#0 and another haplotype")
    for h in sorted(n):
        U = collections.defaultdict(list)
        for d in (Q[h], T[h]):
            for s, v in d.items(): U[s] += v
        row = f"{name}\t{paf}\t{h}\t{n[h]}\t{ulen(Q[h]) / TOT:.4f}\t{ulen(T[h]) / TOT:.4f}\t{ulen(U) / TOT:.4f}"; o.write(row + "\n"); log(row)
log("done")
