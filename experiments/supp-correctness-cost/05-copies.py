"""Returned bases outside the best minimap2 alignment (panel b), and how many of them lie in another copy of the region: in an alignment of 05-copies.sh to the same haplotype.
outside_joined: of the others, those in no single FastGA alignment ($W/pieces of 02-yeast.sh), so impg returns them because -d joins two alignments across them.
extra_calls: haplotypes that impg refine lists although minimap2 asm20 has no homolog there. extra_calls_in_copies: of these, those where alignments of 05-copies.sh on one strand reach the interval of refine and cover at least 90% of the first and of the last 1 kb of the region.
The 4,031 regions of the even chromosomes, 42 other S. cerevisiae haplotypes, bases of each region and haplotype counted once.
Usage: python3 -I 05-copies.py S W OUT_TSV SETTING...   (S = syng-vs-paf-settings: regions, truth, svp.py)"""
import sys
from collections import Counter, defaultdict
S, W, out, *runs = sys.argv[1:]
sys.path.insert(0, f"{S}/scripts")
from svp import covered, overlap_bp, union
hap = lambda c: "#".join(c.split("#")[:2])
rd = lambda p: (l.rstrip("\n").split("\t") for l in open(p))
size = lambda v: sum(b - a for a, b in v)
cer = {f[0] for f in rd(f"{W}/copies/haps.txt")}
reg, length = ({f[0]: v(f) for f in rd(f"{S}/regions/regions.tsv") if f[3] == "holdout"} for v in (lambda f: f[2], lambda f: int(f[6]) - int(f[5])))
best, copies = (defaultdict(lambda: defaultdict(list)) for _ in range(2))   # region and haplotype -> contig -> intervals (copies: also the strand and the interval on the region)
spans = {(f[0], f[1]) for f in rd(f"{S}/regions/truth.tsv") if f[2] == "1"}
for f in rd(f"{S}/regions/truth.tsv"):
    if f[0] in reg and f[1] in cer and f[-1] != "-":
        for x in f[-1].split(","): c, ab = x.rsplit(":", 1); best[f[0], f[1]][c].append(tuple(map(int, ab.split("-"))))
for h in cer:
    for f in rd(f"{W}/copies/{h}.paf"): copies[f[0], h][f[5]].append((int(f[7]), int(f[8]), f[4], int(f[2]), int(f[3])))


def copy(x, c, s, e):
    L = length[x]; f = min(L, 1000)
    return any(min(covered(q, 0, f), covered(q, L - f, L)) >= 0.9 * f for q in ([p[3:] for p in copies[x, hap(c)][c] if p[2] == t and p[0] < e and s < p[1]] for t in "+-"))


KEYS = ("returned", "outside", "outside_in_copies", "outside_joined", "extra_calls", "extra_calls_in_copies")
with open(out, "w") as o:
    o.write("setting\tstratum\t" + "\t".join(KEYS) + "\n")
    for r in runs:
        q, single, n = defaultdict(list), defaultdict(list), defaultdict(Counter)
        for f in rd(f"{W}/runs/{r}/q.bed"):
            if f[3] in reg and hap(f[0]) in cer: q[f[3], f[0]].append((int(f[1]), int(f[2])))
        fastga = r.startswith("paf")
        for f in rd(f"{W}/pieces/{r.rsplit('.', 1)[0]}.bedpe") if fastga else (): single[f[6], f[0]].append((int(f[1]), int(f[2])))
        for (x, c), v in q.items():
            u, b = union(v), best[x, hap(c)][c]; every = b + [p[:2] for p in copies[x, hap(c)][c]]; m = overlap_bp(u, union(b))
            for z in ("all", reg[x]): n[z] += Counter(returned=size(u), outside=size(u) - m, outside_in_copies=overlap_bp(u, union(every)) - m, outside_joined=size(u) - overlap_bp(u, union(every + single[x, c])))
        extra = defaultdict(bool)
        for c, s, e, x, *_ in rd(f"{W}/runs/{r}/r0.sup"):
            if x in reg and hap(c) in cer and (x, hap(c)) not in spans: extra[x, hap(c)] |= copy(x, c, int(s), int(e))
        for (x, _), k in extra.items():
            for z in ("all", reg[x]): n[z] += Counter(extra_calls=1, extra_calls_in_copies=int(k))
        for z, c in sorted(n.items()): o.write(f"{r}\t{z}\t" + "\t".join("-" if k == "outside_joined" and not fastga else str(c[k]) for k in KEYS) + "\n")
print("done", file=sys.stderr)
