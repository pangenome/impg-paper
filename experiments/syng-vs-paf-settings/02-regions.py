"""Regions on S288C#0: all SGD R64 genes (gene and transposable_element_gene) placed by the R64 -> S288C#0 minimap2 asm5 alignment, MAL1.core, and seeded random
tiles of 5, 20 and 100 kb, up to 100 per size and stratum, no two tiles of one size overlapping.
Stratum: subtelomere (overlaps the 25 kb at either chromosome end), else ty (overlaps a full Ty element, SGD
LTR_retrotransposon placed the same way), else unique. Half: tuning on chrI, III, V, VII, IX, XI, XIII, XV, holdout on the
even chromosomes, fixed before any result (chromosomes keep overlapping tiles and neighbouring genes in one half).
Usage: python3 -I 02-regions.py SGD_GFF_GZ R64_PAF REF_FAI OUT_PREFIX   (writes OUT_PREFIX.bed and OUT_PREFIX.tsv)
"""
import sys, gzip, random, os
from urllib.parse import unquote
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from svp import log, read_paf

gff, r64paf, fai, out = sys.argv[1:5]
REF, SUBTEL, QUOTA, SEED = "S288C#0#", 25000, 100, 20261221
TUNING = {"chrI", "chrIII", "chrV", "chrVII", "chrIX", "chrXI", "chrXIII", "chrXV"}
log(f"start regions: gff {gff}, r64 paf {r64paf}, fai {fai}, subtelomere {SUBTEL} bp, quota {QUOTA}, seed {SEED}")
clen = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(fai) if l.startswith(REF) and not l.startswith(REF + "chrMT")}
assert len(clen) == 16, clen
recs = read_paf(r64paf)


def place(c, s, e):
    """R64 [s, e) on chromosome c -> S288C#0 interval, or (None, reason)."""
    for r in recs.get(c, []):
        if r.qs <= s and e <= r.qe:
            if r.tn != REF + c:
                return None, "other chromosome"
            a, b = r.lift(s), r.lift(e)
            a, b = min(a, b), max(a, b)
            if abs((b - a) - (e - s)) > max(100, 0.1 * (e - s)):
                return None, "length changed"
            return (a, b), None
    return None, "no single record"


genes, tys, drop = [], [], {}
for line in gzip.open(gff, "rt"):
    if line.startswith("##FASTA"):
        break
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    if f[2] not in ("gene", "transposable_element_gene", "LTR_retrotransposon") or f[0] == "chrmt":
        continue
    ident = unquote(dict(x.split("=", 1) for x in f[8].split(";"))["ID"])
    iv, why = place(f[0], int(f[3]) - 1, int(f[4]))
    if iv is None:
        drop[(f[2], why)] = drop.get((f[2], why), 0) + 1
        continue
    (tys if f[2] == "LTR_retrotransposon" else genes).append((REF + f[0], iv[0], iv[1], ident))
log(f"placed {len(genes)} genes and {len(tys)} Ty elements on S288C#0; dropped {drop}")


def stratum(c, s, e):
    if s < SUBTEL or e > clen[c] - SUBTEL:
        return "subtelomere"
    if any(tc == c and ts < e and s < te for tc, ts, te, _ in tys):
        return "ty"
    return "unique"


rows = [(c, s, e, "gene:" + n, "gene", "gene") for c, s, e, n in genes if e - s >= 101]  # impg query and refine reject ranges < 101 bp
log(f"dropped {len(genes) - len(rows)} genes shorter than 101 bp on S288C#0")
rows.append(("S288C#0#chrVII", 1070456, 1078832, "named:MAL1.core", "named", "named"))
rng = random.Random(SEED)
chroms = sorted(clen)
weights = [clen[c] for c in chroms]
for size, tag in ((5000, "5k"), (20000, "20k"), (100000, "100k")):
    got, n = {"subtelomere": [], "ty": [], "unique": []}, 0
    while min(len(v) for v in got.values()) < QUOTA and n < 200000:
        n += 1
        c = rng.choices(chroms, weights)[0]
        s = rng.randrange(0, clen[c] - size + 1)
        k = stratum(c, s, s + size)
        if len(got[k]) >= QUOTA or any(oc == c and os_ < s + size and s < os_ + size for v in got.values() for oc, os_ in v):
            continue
        got[k].append((c, s))
    for k, v in got.items():
        for i, (c, s) in enumerate(sorted(v, key=lambda x: (chroms.index(x[0]), x[1]))):
            rows.append((c, s, s + size, f"tile{tag}:{k}:{i:03d}", f"tile{tag}", k))
    log(f"tiles {tag}: {n} draws, accepted {', '.join(f'{k} {len(v)}' for k, v in got.items())}")
with open(out + ".bed", "w") as b, open(out + ".tsv", "w") as t:
    t.write("name\tclass\tstratum\thalf\tchrom\tstart\tend\tlength\n")
    for c, s, e, name, cls, st in rows:
        st = stratum(c, s, e) if cls in ("gene", "named") else st
        half = "tuning" if c.split("#")[-1] in TUNING else "holdout"
        b.write(f"{c}\t{s}\t{e}\t{name}\n")
        t.write(f"{name}\t{cls}\t{st}\t{half}\t{c}\t{s}\t{e}\t{e - s}\n")
counts = {}
for c, s, e, name, cls, st in rows:
    k = (cls, stratum(c, s, e) if cls in ("gene", "named") else st, "tuning" if c.split("#")[-1] in TUNING else "holdout")
    counts[k] = counts.get(k, 0) + 1
log(f"wrote {len(rows)} regions to {out}.bed/.tsv; per class, stratum, half: {sorted(counts.items())}")
assert len({r[3] for r in rows}) == len(rows), "duplicate region names"
