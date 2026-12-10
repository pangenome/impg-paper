#!/usr/bin/env python3
"""Split impg BED rows of the 129 S288C#0 tile queries into self / same chromosome / other chromosome, per method.
Usage: classify.py WINDOWS_TSV FAI OUTDIR METHOD...   (OUTDIR/METHOD/<i>.bed; for syng, <i>.rep1.bed)
'end' = within 25 kb of a sequence end. Chromosome names drop a trailing _N contig suffix (CIH#1#chrII_2 -> chrII)."""
import sys, re, collections, os
W = [l.rstrip("\n").split("\t") for l in open(sys.argv[1])]
L = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(sys.argv[2])}
O = sys.argv[3]
chrom = lambda s: re.sub(r"_\d+$", "", s.split("#")[2])
CER = {"S288C#0", "ABA#0", "AIC#0", "AIS#1", "AIS#2", "CIH#1"}
END = 25000
for m in sys.argv[4:]:
    bp = collections.Counter(); n = collections.Counter(); win = collections.Counter(); q_end = collections.Counter()
    for i, w in enumerate(W):
        if w[4] != "tile": continue
        f = f"{O}/{m}/{i}.rep1.bed" if m == "syng" else f"{O}/{m}/{i}.bed"
        qs, qe = int(w[2]), int(w[3]); qend = min(qs, L[w[1]] - qe) < END
        other_here = 0
        for l in open(f):
            t, s, e = l.split("\t")[:3]; s, e = int(s), int(e)
            hap = "#".join(t.split("#")[:2]); sp = "cer" if hap in CER else "out"
            if t == w[1] and s < qe and e > qs: k = "self"
            elif chrom(t) == chrom(w[1]): k = "same"
            else:
                k = "other_end" if min(s, L[t] - e) <= END else "other_internal"
                other_here += e - s
                if qend: q_end[sp] += e - s
            bp[sp, k] += e - s; n[sp, k] += 1
        win["with_other"] += other_here > 0
    oth = sum(bp[k] for k in bp if k[1].startswith("other"))
    print(f"== {m}: windows with other-chromosome rows {win['with_other']}/129; other-chromosome bp from the query windows within 25 kb of an end: {sum(q_end.values())/1e6:.2f} of {oth/1e6:.2f} Mb")
    for sp in ("cer", "out"):
        print(sp, *[f"{k} {n[sp,k]} rows {bp[sp,k]/1e6:.2f} Mb" for k in ("self", "same", "other_end", "other_internal")], sep="\t")
