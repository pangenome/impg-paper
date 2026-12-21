"""A fixed random sample (seed 1) of 40 output intervals of setting ab that touch no PAF interval and that main does not output, human CMRG regions without
segmental duplications: class by the independent alignment, aligned region bp, identity, and the UCSC repeat that covers most of the aligned region bases.
Usage: python3 -I 14-sample.py HUMAN_DIR CH_DIR OUT"""
import sys, random
from collections import defaultdict as D
H, CH, out = sys.argv[1:]
reg = {r[0]: r for r in [l.rstrip("\n").split("\t") for l in open(f"{CH}/regions/regions.tsv")][1:]}
rm = D(list)
for l in open(f"{H}/off/rmsk.regions.bed"):
    c, a, b, k = l.rstrip("\n").split("\t"); rm[c].append((int(a), int(b), k))
def read(s):
    d = D(list)
    for l in open(f"{H}/runs/{s}/q.bed"):
        c, a, b, n = l.split("\t")[:4]; d[(n, c)].append((int(a), int(b)))
    return d
T, M, A = read("paf"), read("main"), read("ab")
hit = lambda v, a, b: any(x < b and a < y for x, y in v)
pool = [(n, c, a, b) for (n, c), v in sorted(A.items()) if reg[n][4] == "cmrg_nonsd" and not c.startswith("grch38") for a, b in v
        if not hit(T[(n, c)], a, b) and not hit(M[(n, c)], a, b)]
al = D(list)
for l in open(f"{H}/off/hits.paf"):
    f = l.split("\t"); c, ab = f[1].rsplit(":", 1); s = int(ab.split("-")[0]) - 1
    al[(f[0], c)].append((s + int(f[3]), s + int(f[4]), int(reg[f[0]][2]) + int(f[8]), int(reg[f[0]][2]) + int(f[9]), int(f[10]) / int(f[11])))
random.seed(1); S = random.sample(pool, 40)
with open(out, "w") as o:
    o.write("region\tcontig\tstart\tend\tlength\tregion_length\thits\taligned_region_bp\tbest_identity\ttop_repeat\ttop_repeat_share\n")
    for n, c, a, b in S:
        h = [x for x in al[(n, c)] if x[0] < b and a < x[1]]
        t = sum(x[3] - x[2] for x in h); w = D(int)
        for x in h:
            for p, q, k in rm[reg[n][1]]:
                if p < x[3] and x[2] < q: w[k] += min(q, x[3]) - max(p, x[2])
        k = max(w, key=w.get) if w else "-"
        o.write(f"{n}\t{c}\t{a}\t{b}\t{b - a}\t{int(reg[n][3]) - int(reg[n][2])}\t{len(h)}\t{t}\t{max([x[4] for x in h], default=0):.3f}\t{k}\t{w[k] / t if t else 0:.2f}\n")
print(f"pool {len(pool)}, sample {len(S)}", file=sys.stderr)
