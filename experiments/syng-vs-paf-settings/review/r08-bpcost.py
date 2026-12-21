"""Where -d 40k adds query bp outside the truth (bp precision cost): per region, cer42, the extra query bp of PAF -d 40k over
-d 10k and the extra bp that fall outside the truth intervals; top regions and totals per half and class.
Usage: python3 -I r08-bpcost.py W SPECIES_TSV OUT_TSV
"""
import sys, os, time
from collections import defaultdict, Counter
W, species, out = sys.argv[1:4]
sys.path.insert(0, f"{W}/scripts")
from svp import union, overlap_bp
log = lambda m: print(f"[{time.strftime('%F %T %Z')}] {m}", file=sys.stderr, flush=True)
cer = {l.split("\t")[0] for l in open(species) if l.rstrip("\n").split("\t")[1] == "Saccharomyces cerevisiae"} - {"S288C#0"}
reg = {f[0]: f for f in (l.rstrip("\n").split("\t") for l in list(open(f"{W}/regions/regions.tsv"))[1:])}
tiv = defaultdict(lambda: defaultdict(list))
for l in list(open(f"{W}/regions/truth.tsv"))[1:]:
    f = l.rstrip("\n").split("\t")
    if f[1] in cer and f[-1] != "-":
        for x in f[-1].split(","):
            c, ab = x.rsplit(":", 1); a, b = ab.split("-")
            tiv[f[0]][c].append((int(a), int(b)))


def q(d):
    iv = defaultdict(lambda: defaultdict(list))
    for l in open(f"{W}/runs/paf.d{d}/q.bed"):
        c, a, b, n = l.split("\t")[:4]
        if "#".join(c.split("#")[:2]) in cer:
            iv[n][c].append((int(a), int(b)))
    out_bp = Counter(); off = Counter()
    for n, v in iv.items():
        for c, x in v.items():
            u = union(x)
            bp = sum(b - a for a, b in u)
            out_bp[n] += bp; off[n] += bp - overlap_bp(u, union(tiv[n].get(c, [])))
    return out_bp, off


(o10, f10), (o40, f40) = q("10k"), q("40k")
rows = sorted(((f40[n] - f10[n], o40[n] - o10[n], n) for n in reg), reverse=True)
tot = Counter()
for dx, do, n in rows:
    tot[(reg[n][3], reg[n][1])] += dx
with open(out, "w") as fh:
    fh.write("region\tclass\tstratum\thalf\tchrom\tstart\tend\textra_bp_d40k_minus_d10k\textra_bp_outside_truth\n")
    for dx, do, n in rows[:30]:
        r = reg[n]
        fh.write(f"{n}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4].split('#')[-1]}\t{r[5]}\t{r[6]}\t{do}\t{dx}\n")
for k, v in sorted(tot.items()):
    log(f"bp outside truth added by -d 40k over -d 10k, {k}: {v}")
log(f"top 30 regions hold {sum(r[0] for r in rows[:30])} of {sum(r[0] for r in rows)} added bp outside the truth")
