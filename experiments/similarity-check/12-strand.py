#!/usr/bin/env python3
"""Strand of every homolog that impg similarity compares (its intervals and strands as impg query -o maf writes them) against the bases of
its unmerged pieces (--no-merge --consider-strandness) and against the strand of impg query -o bed.
Usage: 12-strand.py WORKDIR SCRATCH; writes WORKDIR/tables/b.strand.tsv, one row per homolog with pieces on both strands or another strand in the BED, and b.strand.summary.tsv"""
import collections, sys, numpy as np
W, L = sys.argv[1:3]; n = both = fewer = bed = bedfewer = twice = missing = 0; out = open(f"{W}/tables/b.strand.tsv", "w")
print("region", "sequence", "start", "end", "strand", "strand_in_bed", "bp_plus", "bp_minus", "strand_with_fewer_bases", "pieces", sep="\t", file=out)
for s in ("genes", "windows"):
    raw = collections.defaultdict(list); B = {}
    for l in open(f"{W}/bed/{s}.raw.bed"): f = l.rstrip("\n").split("\t"); raw[f[3], f[0]].append((int(f[1]), int(f[2]), f[5]))
    for l in open(f"{W}/bed/{s}.d25k.bed"): f = l.rstrip("\n").split("\t"); B[f[3], f[0], int(f[1]), int(f[2])] = f[5]
    for r in [l.split()[3] for l in open(f"{W}/bed/{s}.bed")]:
        for l in open(f"{L}/impg/{r}/maf"):
            if not l.startswith("s "): continue
            _, c, st, k, z, tot, _ = l.split(); st, k = int(st), int(k); a = st if z == "+" else int(tot) - st - k; b = a + k; n += 1
            m = {x: np.zeros(k, bool) for x in "+-"}; p = []
            for x, y, q in sorted(raw[r, c]):
                if x < b and y > a: m[q][max(x - a, 0):y - a] = True; p.append(f"{x}-{y}{q}")
            v = {x: int(m[x].sum()) for x in "+-"}; w = v[z] < v["-" if z == "+" else "+"]; t = B.get((r, c, a, b), "absent"); missing += t == "absent"
            both += v["+"] > 0 and v["-"] > 0; fewer += w; bed += t not in (z, "absent"); u = t in v and v[t] < v["-" if t == "+" else "+"]; bedfewer += u; twice += w and u
            if (v["+"] and v["-"]) or t != z: print(r, c, a, b, z, t, v["+"], v["-"], int(w), ",".join(p), sep="\t", file=out)
with open(f"{W}/tables/b.strand.summary.tsv", "w") as f:
    for k, v in (("homologs", n), ("pieces_on_both_strands", both), ("maf_on_the_strand_with_fewer_bases", fewer), ("bed_on_the_strand_with_fewer_bases", bedfewer), ("both_on_the_strand_with_fewer_bases", twice), ("other_strand_in_bed_than_in_maf", bed), ("not_in_the_bed", missing)): print(k, v, sep="\t", file=f)
