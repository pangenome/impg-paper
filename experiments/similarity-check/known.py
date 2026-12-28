#!/usr/bin/env python3
"""Sequences with a known answer: copies of a random 10 kb reference with known changes, their exact alignments to it as PAF, and
the gap-compressed identity and Jaccard similarity each haplotype pair must have. Usage: known.py OUTDIR"""
import random, sys
O = sys.argv[1]; random.seed(7); B = "ACGT"
ref = "".join(random.choice(B) for _ in range(10000)); rc = lambda s: s[::-1].translate(str.maketrans(B, "TGCA"))
snp = lambda s, n, off: "".join(B[(B.index(c) + 1 + i % 3) % 4] if i % (len(s) // n) == off else c for i, c in enumerate(s))
ins = "".join(random.choice(B) for _ in range(500)); fa, paf = open(f"{O}/known.fa", "w"), open(f"{O}/known.paf", "w")
def add(name, *parts):  # parts: (sequence or None for a deletion, reference start, reference end, kind)
    s = "".join(p[0] or "" for p in parts); print(f">{name}\n{s}", file=fa); q = 0; rec = []
    for t, a, b, k in parts:
        if k == "-": print(name, len(s), q, q + b - a, "-", "ref#0#chr1", 10000, a, b, b - a, b - a, 60, f"cg:Z:{b - a}=", sep="\t", file=paf)
        elif k == "I": rec.append((q, q + len(t), a, a, f"{len(t)}I"))
        elif k == "D": rec.append((q, q, a, b, f"{b - a}D"))
        else: rec.append((q, q + b - a, a, b, "".join(f"1{'=' if x == y else 'X'}" for x, y in zip(t, ref[a:b]))))
        q += len(t or "")
    while rec:  # one record per run of pieces that touch each other
        n = 1
        while n < len(rec) and rec[n][0] == rec[n - 1][1] and rec[n][2] == rec[n - 1][3]: n += 1
        r, rec = rec[:n], rec[n:]
        if name != "ref#0#chr1": print(name, len(s), r[0][0], r[-1][1], "+", "ref#0#chr1", 10000, r[0][2], r[-1][3], 0, 0, 60, "cg:Z:" + "".join(x[4] for x in r), sep="\t", file=paf)
R = lambda a, b: (ref[a:b], a, b, "=")
add("ref#0#chr1", R(0, 10000))
add("snp#0#chr1", (snp(ref, 100, 50), 0, 10000, "="))
add("del#0#chr1", R(0, 4000), (None, 4000, 4500, "D"), R(4500, 10000))
add("ins#0#chr1", R(0, 7000), (ins, 7000, 7000, "I"), R(7000, 10000))
add("dup#0#chr1", R(0, 6000), (ref[4000:6000], 6000, 6000, "I"), R(6000, 10000))
add("half#0#chr1", R(0, 5000))
add("inv#0#chr1", R(0, 4000), (rc(ref[4000:6000]), 4000, 6000, "-"), R(6000, 10000))
add("two#0#chr1", R(0, 10000)); add("two#0#chr2", R(0, 10000))
add("mix#0#chr1", R(0, 10000)); add("mix#0#chr2", (snp(ref, 1000, 5), 0, 10000, "="))
add("mid#0#chr1", R(0, 4250), (ins[:10], 4250, 4250, "I"), R(4250, 10000))
# pair, gap-compressed identity, Jaccard of the shared bases, from the changes above
T = [("snp", 9900, 100, 0, 10000, 10000), ("del", 9500, 0, 1, 9500, 10000), ("ins", 10000, 0, 1, 10500, 10000), ("dup", 10000, 0, 1, 12000, 10000), ("half", 5000, 0, 1, 5000, 10000), ("mid", 10000, 0, 1, 10010, 10000)]
with open(f"{O}/truth.tsv", "w") as f:
    print("a\tb\tmatches\tmismatches\tgaps\tidentity\tjaccard", file=f)
    for n, m, x, g, la, lb in T: print(f"{n}#0\tref#0\t{m}\t{x}\t{g}\t{m / (m + x + g):.7f}\t{m / (la + lb - m):.7f}", file=f)
    print(f"mix#0\ttwo#0\t19000\t1000\t0\t{0.95:.7f}\t{19000 / 21000:.7f}", file=f)
