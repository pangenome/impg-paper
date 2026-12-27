"""Returned bases outside the best minimap2 alignment (panel b), and how many of them lie in another copy of the region: in an alignment of 05-copies.sh to the same haplotype.
The 4,031 regions of the even chromosomes, 42 other S. cerevisiae haplotypes, bases of each region and haplotype counted once.
Usage: python3 -I 05-copies.py S W OUT_TSV SETTING...   (S = syng-vs-paf-settings: regions, truth, svp.py)"""
import sys
from collections import Counter, defaultdict
S, W, out, *runs = sys.argv[1:]
sys.path.insert(0, f"{S}/scripts")
from svp import overlap_bp, union
hap = lambda c: "#".join(c.split("#")[:2])
rd = lambda p: (l.rstrip("\n").split("\t") for l in open(p))
size = lambda v: sum(b - a for a, b in v)
cer = {f[0] for f in rd(f"{W}/copies/haps.txt")}
reg = {f[0]: f[2] for f in rd(f"{S}/regions/regions.tsv") if f[3] == "holdout"}
best, copies = (defaultdict(lambda: defaultdict(list)) for _ in range(2))   # region and haplotype -> contig -> intervals
for f in rd(f"{S}/regions/truth.tsv"):
    if f[0] in reg and f[1] in cer and f[-1] != "-":
        for x in f[-1].split(","): c, ab = x.rsplit(":", 1); best[f[0], f[1]][c].append(tuple(map(int, ab.split("-"))))
for h in cer:
    for f in rd(f"{W}/copies/{h}.paf"): copies[f[0], h][f[5]].append((int(f[7]), int(f[8])))
KEYS = ("returned", "outside", "outside_in_copies")
with open(out, "w") as o:
    o.write("setting\tstratum\t" + "\t".join(KEYS) + "\n")
    for r in runs:
        q, n = defaultdict(list), defaultdict(Counter)
        for f in rd(f"{W}/runs/{r}/q.bed"):
            if f[3] in reg and hap(f[0]) in cer: q[f[3], f[0]].append((int(f[1]), int(f[2])))
        for (x, c), v in q.items():
            u, b = union(v), best[x, hap(c)][c]; every = union(b + copies[x, hap(c)][c]); m = overlap_bp(u, union(b))
            for z in ("all", reg[x]): n[z] += Counter(returned=size(u), outside=size(u) - m, outside_in_copies=overlap_bp(u, every) - m)
        for z, c in sorted(n.items()): o.write(f"{r}\t{z}\t" + "\t".join(str(c[k]) for k in KEYS) + "\n")
print("done", file=sys.stderr)
