#!/usr/bin/env python3
"""Classify the BED rows of the 129 S288C#0 tile projections of one method.
Usage: classify_rows.py WINDOWS_TSV REPEATS_BED R64_GFF_GZ S288C0_VS_R64_PAF PROJ_DIR METHOD OUT_TSV
Kind (as experiments/window-offtarget/classify.py): self (the tile itself), same (same chromosome), other (other chromosome);
chromosome names drop a trailing _N contig suffix.
content class (every haplotype): overlap with yeast11 repeat intervals (annotate.py, R64 features mapped with minimap2), priority
  Ty/LTR > Y'/X/telomere > tRNA > none, any overlap counts; ty_bp = row bp inside Ty or LTR intervals.
lift class (S288C#0 rows only, the 2026-12-08 method): lift the row to R64 through the primary same-chromosome minimap2
  alignments of S288C#0 to R64 and intersect R64 features (telomere included); 'unlifted' when no alignment covers the row."""
import sys, re, gzip, time, collections, bisect, urllib.parse
log = lambda m: print(f"[{time.strftime('%F %T %Z')}] {m}", file=sys.stderr, flush=True)
win_f, rep_f, gff, paf, pdir, method, out = sys.argv[1:8]
log(f"inputs windows={win_f} repeats={rep_f} gff={gff} paf={paf} proj={pdir} method={method} out={out}")
W = [l.rstrip("\n").split("\t") for l in open(win_f)]
chrom = lambda s: re.sub(r"_\d+$", "", s.split("#")[2])
GROUP = {"Ty": "Ty/LTR", "LTR": "Ty/LTR", "Y_prime": "Y'/X/telomere", "X": "Y'/X/telomere", "telomeric_repeat": "Y'/X/telomere",
         "telomere": "Y'/X/telomere", "tRNA": "tRNA"}
ORDER = ["Ty/LTR", "Y'/X/telomere", "tRNA"]

def merged(ivs):
    out = []
    for s, e in sorted(ivs):
        if out and s <= out[-1][1]: out[-1][1] = max(out[-1][1], e)
        else: out.append([s, e])
    return [tuple(x) for x in out]

def overlap(ivs, s, e):  # ivs merged and sorted
    i = bisect.bisect_left(ivs, (s, -1)); i = max(0, i - 1); bp = 0
    while i < len(ivs) and ivs[i][0] < e:
        bp += max(0, min(e, ivs[i][1]) - max(s, ivs[i][0])); i += 1
    return bp

rep = collections.defaultdict(list)
for l in open(rep_f):
    c = l.split("\t"); rep[c[0], GROUP[c[3]]].append((int(c[1]), int(c[2])))
rep = {k: merged(v) for k, v in rep.items()}
log(f"repeat interval sets {len(rep)}")

feats = collections.defaultdict(list)
for line in gzip.open(gff, "rt"):
    if line.startswith("##FASTA"): break
    c = line.rstrip("\n").split("\t")
    if line.startswith("#") or len(c) != 9 or c[2] not in ("LTR_retrotransposon", "long_terminal_repeat", "Y_prime_element", "X_element",
                                                         "X_element_combinatorial_repeat", "telomeric_repeat", "telomere", "tRNA_gene"): continue
    g = {"LTR_retrotransposon": "Ty", "long_terminal_repeat": "LTR", "Y_prime_element": "Y_prime", "X_element": "X",
         "X_element_combinatorial_repeat": "X", "telomeric_repeat": "telomeric_repeat", "telomere": "telomere", "tRNA_gene": "tRNA"}[c[2]]
    feats[c[0], GROUP[g]].append((int(c[3]) - 1, int(c[4])))
feats = {k: merged(v) for k, v in feats.items()}

aln = collections.defaultdict(list)
for l in open(paf):
    c = l.rstrip("\n").split("\t")
    tags = dict(t.split(":", 2)[0::2] for t in c[12:])
    if tags.get("tp") != "P" or c[5] != c[0].split("#")[-1].replace("chrMT", "chrmt"): continue
    aln[c[0]].append((int(c[2]), int(c[3]), c[4], c[5], int(c[7]), int(c[8]), tags["cg"]))
log(f"lift alignments {sum(map(len, aln.values()))} over {len(aln)} S288C#0 sequences")

def lift(q, s, e):
    """R64 intervals covered by the S288C#0 interval [s, e), through the cigar of each primary alignment."""
    res = []
    for qs, qe, strand, t, ts, te, cg in aln.get(q, []):
        a, b = max(s, qs), min(e, qe)
        if a >= b: continue
        tp, qp, lo, hi = ts, (qs if strand == "+" else qe), None, None
        for n, op in re.findall(r"(\d+)([MIDNX=])", cg):
            n = int(n)
            if op in "M=X":
                q0, q1 = (qp, qp + n) if strand == "+" else (qp - n, qp)
                x, y = max(a, q0), min(b, q1)
                if x < y:
                    t0 = tp + (x - q0) if strand == "+" else tp + (q1 - y)
                    t1 = t0 + (y - x)
                    lo = t0 if lo is None else min(lo, t0); hi = t1 if hi is None else max(hi, t1)
                tp += n; qp = qp + n if strand == "+" else qp - n
            elif op == "I": qp = qp + n if strand == "+" else qp - n
            else: tp += n
        if lo is not None: res.append((t, lo, hi))
    return res

rows, n_files = [], 0
for i, w in enumerate(W):
    if w[4] != "tile": continue
    qs, qe = int(w[2]), int(w[3]); n_files += 1
    for l in open(f"{pdir}/{i}.bed"):
        t, s, e = l.split("\t")[:3]; s, e = int(s), int(e)
        kind = "self" if (t == w[1] and s < qe and e > qs) else ("same" if chrom(t) == chrom(w[1]) else "other")
        hap = "#".join(t.split("#")[:2])
        ov = {g: overlap(rep.get((t, g), []), s, e) for g in ORDER}
        cc = next((g for g in ORDER if ov[g] > 0), "none")
        lc = "."
        if hap == "S288C#0" and kind == "other":
            L = lift(t, s, e)
            lc = "unlifted" if not L else next((g for g in ORDER if any(overlap(feats.get((r, g), []), a, b) > 0 for r, a, b in L)), "none")
        rows.append((method, i, w[0], t, s, e, e - s, kind, hap, cc, ov["Ty/LTR"], lc))
with open(out, "w") as o:
    o.write("method\ttile\tquery\ttarget\tstart\tend\tlen\tkind\thap\tcontent_class\tty_bp\tlift_class\n")
    for r in rows: o.write("\t".join(map(str, r)) + "\n")
oth = [r for r in rows if r[7] == "other"]
log(f"{method}: tiles {n_files}, rows {len(rows)}, other-chromosome rows {len(oth)} ({sum(r[6] for r in oth)} bp)")
