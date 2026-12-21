"""Multi-copy yeast genes: copies of each gene on each of the 47 haplotypes (06-yeast-copies.sh; hit identity >= 0.9, gene coverage >= 0.5,
overlapping hits merged) that each setting finds (q.bed intervals of the gene cover >= 50% of the copy). Only gene-haplotype pairs with at least 2
copies count; Ty genes (SGD transposable_element_gene, stratum ty) apart. Per half, hapset cer42 / non5 and stratum.
Usage: python3 -I 08-yeast-copies.py YEAST_DIR S SPECIES OUT SETTING..."""
import sys, glob, os
from collections import defaultdict as D
Y, S, species, out, *settings = sys.argv[1:]
hap = lambda c: "#".join(c.split("#")[:2])
sp = dict(l.rstrip("\n").split("\t")[:2] for l in open(species))
hdr, *rows = [l.rstrip("\n").split("\t") for l in open(f"{S}/regions/regions.tsv")]
reg = {r[0]: dict(zip(hdr, r)) for r in rows}
name = dict(l.rstrip("\n").split("\t") for l in open(f"{Y}/copies/genes.tsv"))
cop = D(lambda: D(list))
for f in glob.glob(f"{Y}/copies/*.paf"):
    for l in open(f):
        x = l.split("\t")
        if int(x[9]) / int(x[10]) >= 0.9 and (int(x[3]) - int(x[2])) / int(x[1]) >= 0.5:
            cop[(name[x[0]], hap(x[5]))][x[5]].append((int(x[7]), int(x[8])))
def union(v):
    o = []
    for a, b in sorted(v):
        if o and a < o[-1][1]: o[-1][1] = max(o[-1][1], b)
        else: o.append([a, b])
    return o
cop = {k: {c: union(v) for c, v in d.items()} for k, d in cop.items()}
cop = {k: d for k, d in cop.items() if sum(map(len, d.values())) >= 2}
print(f"gene-haplotype pairs with >= 2 copies: {len(cop)}, genes {len({k[0] for k in cop})}, copies {sum(len(v) for d in cop.values() for v in d.values())}", file=sys.stderr)
with open(out, "w") as o:
    o.write("setting\thalf\thapset\tstratum\tpairs\tcopies\tfound\trecall\n")
    for s in settings:
        iv = D(lambda: D(list))
        for l in open(f"{Y}/runs/{s}/q.bed"):
            c, a, b, n = l.split("\t")[:4]
            if (n, hap(c)) in cop: iv[(n, hap(c))][c].append((int(a), int(b)))
        A = D(lambda: [0, 0, 0])
        for (n, h), d in cop.items():
            r = reg[n]; t = f = 0
            for c, v in d.items():
                u = union(iv.get((n, h), {}).get(c, []))
                for a, b in v:
                    t += 1; f += sum(max(0, min(b, y) - max(a, x)) for x, y in u) >= 0.5 * (b - a)
            for g in ("all", r["stratum"]):
                k = A[(r["half"], "cer42" if sp[h] == "Saccharomyces cerevisiae" else "non5", g)]
                k[0] += 1; k[1] += t; k[2] += f
        for k in sorted(A): o.write(f"{s}\t" + "\t".join(k) + f"\t{A[k][0]}\t{A[k][1]}\t{A[k][2]}\t{A[k][2] / A[k][1]:.4f}\n")
