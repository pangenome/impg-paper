"""Write the 20 S288C#0 regions of the comparison as BED (chrom, start, end, name).

Rows: the 5 candidate regions of 05-region.sh (gene span plus 5 kb per side), their 5 gene spans (name.core),
and 10 more genes placed on S288C#0 by exact match of the SGD R64 gene sequence (one hit, either strand), plus 5 kb per side.
Usage: python3 -I 02-regions.py CANDIDATES_BED SGD_GFF_GZ FASTA OUT_BED
"""
import gzip, sys, time

cand, gff, fasta, out = sys.argv[1:]
GENES = ["URA3", "HIS3", "LEU2", "TRP1", "ADE2", "GAL1", "CDC28", "TDH3", "PGK1", "ADH1"]
FLANK = 5000
REF = "S288C#0#"
log = lambda m: print(f"[{time.strftime('%Y-%m-%dT%H:%M:%S%z')}] {m}", file=sys.stderr, flush=True)
log(f"start: candidates {cand}, GFF {gff}, FASTA {fasta}, genes {GENES}, flank {FLANK}")

def read_fasta(lines, keep):
    seqs, name, buf = {}, None, []
    for line in lines:
        line = line.rstrip("\n")
        if line.startswith(">"):
            if name is not None and keep(name):
                seqs[name] = "".join(buf).upper()
            name, buf = line[1:].split()[0], []
        elif name is not None:
            buf.append(line)
    if name is not None and keep(name):
        seqs[name] = "".join(buf).upper()
    return seqs

rows = []
for line in open(cand):
    c, a, b, name, gs, ge = line.split()[:6]
    rows += [(c, int(a), int(b), name), (c, int(gs), int(ge), name + ".core")]
log(f"{len(rows)} rows from {cand}")

genes, r64_lines, in_fasta = {}, [], False
with gzip.open(gff, "rt") as fh:
    for line in fh:
        if line.startswith("##FASTA"):
            in_fasta = True
        elif in_fasta:
            r64_lines.append(line)
        elif not line.startswith("#"):
            f = line.rstrip("\n").split("\t")
            if len(f) == 9 and f[2] == "gene":
                attrs = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
                if attrs.get("gene") in GENES:
                    genes[attrs["gene"]] = (f[0], int(f[3]) - 1, int(f[4]))
missing = [g for g in GENES if g not in genes]
if missing:
    sys.exit(f"genes not in the GFF: {missing}")
r64 = read_fasta(r64_lines, lambda n: True)
ref = read_fasta(open(fasta), lambda n: n.startswith(REF))
log(f"{len(r64)} R64 sequences, {len(ref)} {REF} sequences")
comp = str.maketrans("ACGTN", "TGCAN")
for g in GENES:
    c, s, e = genes[g]
    seq = r64[c][s:e]
    hits = []
    for strand, q in (("+", seq), ("-", seq.translate(comp)[::-1])):
        for name, t in ref.items():
            i = t.find(q)
            while i >= 0:
                hits.append((name, i, i + len(q), strand))
                i = t.find(q, i + 1)
    log(f"{g} R64 {c}:{s}-{e} ({e - s} bp): {len(hits)} exact hits {hits}")
    if len(hits) != 1:
        sys.exit(f"{g}: {len(hits)} exact hits on {REF}, need 1")
    name, a, b, _ = hits[0]
    rows.append((name, max(0, a - FLANK), min(len(ref[name]), b + FLANK), g))
with open(out, "w") as fh:
    for r in rows:
        fh.write("%s\t%d\t%d\t%s\n" % r)
log(f"end: {len(rows)} regions written to {out}")
