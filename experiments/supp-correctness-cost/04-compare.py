"""Two runs of the same regions, row by row (impg query -o bed) and pair by pair (region and haplotype that impg refine lists as spanning).
Pairs: the 42 other S. cerevisiae haplotypes. right: the haplotype spans in the minimap2 truth.
Usage: python3 -I 04-compare.py S SPECIES_TSV OUT_TSV [NAME_A DIR_A NAME_B DIR_B]..."""
import sys
from collections import Counter
S, species, out, *runs = sys.argv[1:]
hap = lambda c: "#".join(c.split("#")[:2])
cer = {l.split("\t")[0] for l in open(species) if l.rstrip("\n").split("\t")[1] == "Saccharomyces cerevisiae"} - {"S288C#0"}
assert len(cer) == 42, len(cer)
half = {l.split("\t")[0]: l.split("\t")[3] for l in open(f"{S}/regions/regions.tsv")}
true = {tuple(l.split("\t")[:2]) for l in open(f"{S}/regions/truth.tsv") if l.split("\t")[2] == "1"}
bed = lambda d: Counter("\t".join(l.rstrip("\n").split("\t")[i] for i in (0, 1, 2, 3, 5)) for l in open(f"{d}/q.bed"))
sup = lambda d: {(n, hap(c)) for c, _, _, n in (l.rstrip("\n").split("\t")[:4] for l in open(f"{d}/r0.sup")) if hap(c) in cer}
with open(out, "w") as o:
    o.write("a\tb\trows_a\trows_b\trows_equal\thalf\tpairs_a\tpairs_b\tonly_a\tonly_a_right\tonly_b\tonly_b_right\n")
    for na, da, nb, db in zip(*[iter(runs)] * 4):
        qa, qb, sa, sb = bed(da), bed(db), sup(da), sup(db)
        for h in ("tuning", "holdout"):
            a, b = ({p for p in s if half[p[0]] == h} for s in (sa, sb))
            o.write("\t".join(map(str, (na, nb, sum(qa.values()), sum(qb.values()), sum((qa & qb).values()), h, len(a), len(b), len(a - b), len((a - b) & true), len(b - a), len((b - a) & true)))) + "\n")
            print(f"{na} against {nb}, {h}: only a {sorted(a - b)[:5]}, only b {sorted(b - a)[:5]}", file=sys.stderr)
