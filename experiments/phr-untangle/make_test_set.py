#!/usr/bin/env python3
"""Synthetic subtelomeric flanks with planted pseudo-homologous regions (PHRs).

Four chromosomes (chr1-chr4), a p-arm and a q-arm flank each, six haplotypes
(S1-S6). Flanks are 100 kb, except haplotype S6 (98.5 kb, not a multiple of the
5 kb PHR window; it lacks the 1.5 kb at the centromere side). The telomere is at position 0 of a p-arm flank and at the
last base of a q-arm flank. Each haplotype is its arm's base sequence with
0.2% substitutions and 0.05% 1 bp indels.

Planted blocks (base sequences; each chromosome copy differs by 1%):
  A  chr1p and chr2p share the first 40 kb (same strand).
     Haplotypes S4 and S5 of chr1p carry the chr2 copy of A (an exchange).
  B  chr1q and chr3q share the last 35 kb; chr3q holds it reverse-complemented.
     Haplotype S3 of chr3q carries the chr1 copy of B.
  C  chr3p [0,15k) and [25k,40k) are shared with the last 40 kb of chr2q,
     reverse-complemented, around 10 kb that differ (two failing 5 kb windows).
  D  chr4p of S1-S3 starts with a 20 kb copy of chr1p [40k,60k); S4-S6 do not.
     chr4p windows there see 6 chr1 hits but only 3 chr4 hits (itself included),
     and chr1p windows see only 3 chr4 partners: no PHR from D under the 2026 rule.

Outputs: <prefix>.fa, <prefix>.expected_2026.tsv (PHRs the 2026 rule should
call), <prefix>.expected_2023.tsv (reference regions with discordant hit orders
that the 2023 rule should call, with S1 as the reference and S2-S6 as queries),
<prefix>.anchors.tsv (query -> reference of the same arm).
"""
import argparse
import random
import sys

COMP = str.maketrans("ACGT", "TGCA")
L, L6, W = 100_000, 98_500, 5_000


def rc(s):
    return s.translate(COMP)[::-1]


def rand_seq(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def mutate(rng, s, sub, indel):
    out = []
    for b in s:
        r = rng.random()
        if r < sub:
            out.append(rng.choice([x for x in "ACGT" if x != b]))
        elif r < sub + indel / 2:
            continue  # deletion
        elif r < sub + indel:
            out.append(b + rng.choice("ACGT"))  # insertion after b
        else:
            out.append(b)
    return "".join(out)


def fit(rng, s, n):
    """Trim or pad (random bases) to exactly n bp, keeping block coordinates
    of the planted design within 1-2 bp despite indels."""
    return s[:n] if len(s) >= n else s + rand_seq(rng, n - len(s))


def name(h, c, arm):
    return f"S{h}#1#c{h}{c}{arm[0]}_chr{c}_{arm}"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--prefix", required=True)
    ap.add_argument("--seed", type=int, default=20261203)
    a = ap.parse_args()
    rng = random.Random(a.seed)
    print(f"make_test_set: seed {a.seed}, prefix {a.prefix}", file=sys.stderr)

    blk = {k: rand_seq(rng, n) for k, n in [("A", 40_000), ("B", 35_000), ("C1", 15_000), ("C2", 15_000)]}
    ver = {(k, c): mutate(rng, blk[k], 0.01, 0.0) for k, cs in
           [("A", (1, 2)), ("B", (1, 3)), ("C1", (2, 3)), ("C2", (2, 3))] for c in cs}
    base = {(c, arm): rand_seq(rng, L) for c in (1, 2, 3, 4) for arm in ("parm", "qarm")}

    def hap_base(h, c, arm, n):
        # a shorter flank loses bases at its centromere side, never inside
        s = list(base[(c, arm)][:n] if arm == "parm" else base[(c, arm)][L - n:])

        def put(start, seq):
            s[start:start + len(seq)] = list(seq)

        if (c, arm) == (1, "parm"):
            put(0, ver[("A", 2 if h in (4, 5) else 1)])
        if (c, arm) == (2, "parm"):
            put(0, ver[("A", 2)])
        if (c, arm) == (1, "qarm"):
            put(n - 35_000, ver[("B", 1)])
        if (c, arm) == (3, "qarm"):
            put(n - 35_000, rc(ver[("B", 1 if h == 3 else 3)]))
        if (c, arm) == (3, "parm"):
            put(0, ver[("C1", 3)])
            put(25_000, ver[("C2", 3)])
        if (c, arm) == (2, "qarm"):
            put(n - 15_000, rc(ver[("C1", 2)]))
            put(n - 40_000, rc(ver[("C2", 2)]))
        if (c, arm) == (4, "parm") and h <= 3:
            put(0, base[(1, "parm")][40_000:60_000])
        assert len(s) == n
        return "".join(s)

    seqs = []
    for h in range(1, 7):
        n = L6 if h == 6 else L
        for c in (1, 2, 3, 4):
            for arm in ("parm", "qarm"):
                seqs.append((name(h, c, arm), fit(rng, mutate(rng, hap_base(h, c, arm, n), 0.002, 0.0005), n)))
    with open(f"{a.prefix}.fa", "w") as f:
        for nm, s in seqs:
            f.write(f">{nm}\n")
            for i in range(0, len(s), 80):
                f.write(s[i:i + 80] + "\n")
    print(f"make_test_set: wrote {len(seqs)} sequences, {sum(len(s) for _, s in seqs)} bp", file=sys.stderr)

    # Expected 2026 calls (windows anchored at 0, as the 2026 caller)
    def last_full(n):
        return ((n - W) // W) * W + W

    exp = []
    for h in range(1, 7):
        n = L6 if h == 6 else L
        q_end = last_full(n)
        for c, arm, region, chrs in [
            (1, "parm", (0, 40_000), "chr1,chr2"), (2, "parm", (0, 40_000), "chr1,chr2"),
            (1, "qarm", (65_000, q_end), "chr1,chr3"), (3, "qarm", (65_000, q_end), "chr1,chr3"),
            (3, "parm", (0, 40_000), "chr2,chr3"), (2, "qarm", (60_000, q_end), "chr2,chr3"),
        ]:
            exp.append((name(h, c, arm), arm, f"chr{c}", *region, chrs))
        # D: only 3 chr4p flanks carry the block, so chr4 has 3 < 5 hits there and no
        # chr4 end has a PHR; chr1p windows at 40-60 kb see only 3 chr4 partners
        for arm in ("parm", "qarm"):
            exp.append((name(h, 4, arm), arm, "chr4", ".", ".", "."))
    exp.sort()
    with open(f"{a.prefix}.expected_2026.tsv", "w") as f:
        f.write("seq\tarm\tself_chr\tregion_start\tregion_end\tchrs_involved\n")
        for e in exp:
            f.write("\t".join(map(str, e)) + "\n")

    with open(f"{a.prefix}.expected_2023.tsv", "w") as f:
        f.write("reference\tstart\tend\tplanted\n")
        f.write(f"{name(1, 1, 'parm')}\t0\t40000\tA: S4,S5 chr1p carry the chr2 copy\n")
        f.write(f"{name(1, 3, 'qarm')}\t{L - 35_000}\t{L}\tB: S3 chr3q carries the chr1 copy\n")
    with open(f"{a.prefix}.anchors.tsv", "w") as f:
        for h in range(2, 7):
            for c in (1, 2, 3, 4):
                for arm in ("parm", "qarm"):
                    f.write(f"{name(h, c, arm)}\t{name(1, c, arm)}\n")
    with open(f"{a.prefix}.references.txt", "w") as f:
        for c in (1, 2, 3, 4):
            for arm in ("parm", "qarm"):
                f.write(name(1, c, arm) + "\n")
    with open(f"{a.prefix}.queries.txt", "w") as f:
        for h in range(2, 7):
            for c in (1, 2, 3, 4):
                for arm in ("parm", "qarm"):
                    f.write(name(h, c, arm) + "\n")


if __name__ == "__main__":
    main()
