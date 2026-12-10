#!/usr/bin/env python3
"""Annotate dropped syncmer nodes with SGD R64 repeat features.

Usage: 06_annotate.py DROPPED_TSV REF_FASTA SGD_GFF_GZ PAF OUT_TSV

Two lines of evidence per dropped node position on S288C#0:
1. position: lift the syncmer start from S288C#0 to R64 with the primary minimap2 alignment of the same
   chromosome (S288C#0#chrX -> chrX, chrMT -> chrmt) and list R64 repeat features that contain it;
2. content: the 63-bp syncmer (either strand) occurs exactly inside the R64 sequence of a feature class.
Also reports the distance from the syncmer to the nearest S288C#0 chromosome end, and labels a node "tandem"
when two of its starts in the window are less than 63 bp apart (a short tandem repeat).
"""
import sys, gzip, re, time, urllib.parse

def log(msg):
    print(f"[{time.strftime('%F %T %Z')}] {msg}", file=sys.stderr, flush=True)

dropped, fasta, gff, paf, out = sys.argv[1:6]
log(f"inputs dropped={dropped} fasta={fasta} gff={gff} paf={paf} out={out}")
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
rc = lambda s: s.translate(COMP)[::-1]
CLASS = {"LTR_retrotransposon": "Ty", "long_terminal_repeat": "LTR", "Y_prime_element": "Y_prime",
         "X_element": "X", "X_element_combinatorial_repeat": "X", "telomeric_repeat": "telomeric_repeat",
         "telomere": "telomere", "tRNA_gene": "tRNA", "rRNA_gene": "rDNA", "external_transcribed_spacer_region": "rDNA",
         "internal_transcribed_spacer_region": "rDNA", "centromere": "centromere"}
PRIORITY = ["rDNA", "Ty", "LTR", "Y_prime", "X", "telomeric_repeat", "telomere", "tRNA", "mt_rRNA", "centromere", "tandem"]

feats, genes, r64 = [], [], {}
with gzip.open(gff, "rt") as f:
    in_fa, name = False, None
    for line in f:
        if line.startswith("##FASTA"):
            in_fa = True
            continue
        if in_fa:
            if line.startswith(">"):
                name = line[1:].split()[0]
                r64[name] = []
            else:
                r64[name].append(line.strip().upper())
            continue
        if line.startswith("#"):
            continue
        c = line.rstrip("\n").split("\t")
        if len(c) != 9:
            continue
        nm = urllib.parse.unquote(re.search(r"Name=([^;]+)", c[8]).group(1)) if "Name=" in c[8] else c[8][:40]
        if c[2] in CLASS:
            cls = "mt_rRNA" if CLASS[c[2]] == "rDNA" and c[0] == "chrmt" else CLASS[c[2]]
            feats.append((c[0], int(c[3]) - 1, int(c[4]), cls, nm.replace("_telomere", "").replace("_centromere", "")))
        elif c[2] == "gene":
            genes.append((c[0], int(c[3]) - 1, int(c[4]), nm))
r64 = {k: "".join(v) for k, v in r64.items()}
feats = sorted(set(feats))  # telomere and centromere records repeat as Parent children with the same span
log(f"R64 sequences {len(r64)} ({sum(map(len, r64.values()))} bp), repeat features {len(feats)}, genes {len(genes)}")

kmers = {}
for chrom, s, e, cls, nm in feats:
    seq = r64[chrom][s:e]
    ks = kmers.setdefault(cls, set())
    for i in range(len(seq) - 62):
        ks.add(seq[i:i + 63])
log("63-mers per class: " + ", ".join(f"{k}={len(v)}" for k, v in kmers.items()))

ref, name = {}, None
with open(fasta) as f:
    for line in f:
        if line.startswith(">"):
            name = line[1:].split()[0]
            if name.startswith("S288C#0#"):
                ref[name] = []
        elif name in ref:
            ref[name].append(line.strip().upper())
ref = {k: "".join(v) for k, v in ref.items()}

aln = {}
with open(paf) as f:
    for line in f:
        c = line.rstrip("\n").split("\t")
        tags = dict(t.split(":", 2)[0::2] for t in c[12:])
        if tags.get("tp") != "P":
            continue
        q, t = c[0], c[5]
        if t != q.split("#")[-1].replace("chrMT", "chrmt"):
            continue
        aln.setdefault(q, []).append((int(c[2]), int(c[3]), c[4], t, int(c[7]), int(c[8]), tags["cg"]))
log(f"primary same-chromosome alignments: {sum(map(len, aln.values()))} over {len(aln)} S288C#0 sequences")

def lift(q, p):
    hits = []
    for qs, qe, strand, t, ts, te, cg in aln.get(q, []):
        if not (qs <= p < qe):
            continue
        tp = ts
        qp = qs if strand == "+" else qe
        for n, op in re.findall(r"(\d+)([MIDNX=])", cg):
            n = int(n)
            if op in "M=X":
                if strand == "+" and qp <= p < qp + n:
                    hits.append((t, tp + p - qp))
                    break
                if strand == "-" and qp - n <= p < qp:
                    hits.append((t, tp + (qp - 1 - p)))
                    break
                tp += n
                qp = qp + n if strand == "+" else qp - n
            elif op == "I":
                if (strand == "+" and qp <= p < qp + n) or (strand == "-" and qp - n <= p < qp):
                    break
                qp = qp + n if strand == "+" else qp - n
            else:
                tp += n
    return hits

cache = {}
with open(dropped) as f, open(out, "w") as o:
    header = next(f).rstrip("\n").split("\t")
    o.write("\t".join(header + ["r64_lift", "r64_repeat_features", "r64_genes", "content_classes", "dist_to_chrom_end", "min_spacing_in_window", "class"]) + "\n")
    n = 0
    for line in f:
        row = dict(zip(header, line.rstrip("\n").split("\t")))
        chrom = row["window"].split(":")[0]
        key = (chrom, row["positions_in_window"])
        if key not in cache:
            lifts, rfeat, rgene, content, dists = [], set(), set(), set(), []
            for ps in row["positions_in_window"].split(","):
                p = int(ps[:-1])
                s = ref[chrom][p:p + 63]
                for cls, ks in kmers.items():
                    if s in ks or rc(s) in ks:
                        content.add(cls)
                dists.append(min(p, len(ref[chrom]) - p - 63))
                for t, tp in lift(chrom, p):
                    lifts.append(f"{t}:{tp}")
                    rfeat |= {f"{cls}:{nm}" for c2, a, b, cls, nm in feats if c2 == t and a < tp + 63 and tp < b}
                    rgene |= {nm for c2, a, b, nm in genes if c2 == t and a < tp + 63 and tp < b}
            ps_sorted = sorted(int(x[:-1]) for x in row["positions_in_window"].split(","))
            min_gap = min((b - a for a, b in zip(ps_sorted, ps_sorted[1:])), default=-1)
            classes = {x.split(":")[0] for x in rfeat} | content
            if 0 < min_gap < 63:
                classes.add("tandem")
            cls = next((c for c in PRIORITY if c in classes), "none")
            cache[key] = [",".join(lifts) or "unlifted", ";".join(sorted(rfeat)) or ".", ";".join(sorted(rgene)) or ".",
                          ",".join(sorted(content)) or ".", str(min(dists)), str(min_gap), cls]
        o.write(line.rstrip("\n") + "\t" + "\t".join(cache[key]) + "\n")
        n += 1
log(f"annotated rows {n}, distinct positions sets {len(cache)}")
