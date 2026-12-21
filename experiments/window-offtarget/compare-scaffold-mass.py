#!/usr/bin/env python3
"""SYNG rows of yeast11 at --syng-min-scaffold-mass 0, 5000, 10000 vs the FastGA projection (impg 9f45c01), per window kind.
Usage: compare-scaffold-mass.py W OUTDIR   (W = run-scaffold-mass.sh output: windows.tsv, fastga/<i>.bed, syng<m>/<i>.{bed,err})
Writes OUTDIR/totals.scaffold-mass.tsv, recall_fastga.scaffold-mass.tsv, per_haplotype.scaffold-mass.tsv.
Classes, recall and precision as in compare-9d150ec.py: per window, union of intervals per target contig, strand ignored, query interval subtracted, summed.
Wall time: sum of per-query wall clock (/usr/bin/time -v); queries ran 32 at a time on cores 64-127 of a shared lambda01."""
import sys, re, collections, time
W, OUT = sys.argv[1:3]
log = lambda m: print(f"[{time.strftime('%F %T %Z')}] {m}", file=sys.stderr, flush=True)
win = [l.rstrip("\n").split("\t") for l in open(f"{W}/windows.tsv")]
KINDS = ["tile", "w2000", "w5000"]
assert collections.Counter(w[4] for w in win) == {"tile": 129, "whole": 17, "w2000": 100, "w5000": 100}
HAPS = ["S288C#0", "ABA#0", "AIC#0", "AIS#1", "AIS#2", "CIH#1", "CBS432#0", "YPS138#0", "CR85#0", "IFO1802#0", "ZP591#0"]
CER = set(HAPS[:6])
hap = lambda c: "#".join(c.split("#")[:2])
chrom = lambda c: re.sub(r"_\d+$", "", c.split("#")[2])
M = {"fastga": "fastga", "syng_mass0": "syng0", "syng_mass5000": "syng5000", "syng_mass10000": "syng10000"}
rows = {m: {i: [(t, int(s), int(e)) for t, s, e in (l.split("\t")[:3] for l in open(f"{W}/{d}/{i}.bed") if l.strip())] for i, w in enumerate(win) if w[4] in KINDS} for m, d in M.items()}
def wall(m, i):
    t = [l.split(": ")[1].strip() for l in open(f"{W}/{M[m]}/{i}.err") if "Elapsed (wall clock)" in l][0].split(":")
    return sum(float(x) * 60 ** k for k, x in enumerate(reversed(t)))
def union(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]: out[-1][1] = max(out[-1][1], e)
        else: out.append([s, e])
    return out
def minus(iv, s0, e0):
    r = []
    for s, e in iv:
        if e <= s0 or s >= e0: r.append([s, e]); continue
        if s < s0: r.append([s, s0])
        if e > e0: r.append([e0, e])
    return r
L = lambda iv: sum(e - s for s, e in iv)
def inter(a, b):
    i = j = x = 0
    while i < len(a) and j < len(b):
        x += max(0, min(a[i][1], b[j][1]) - max(a[i][0], b[j][0]))
        if a[i][1] < b[j][1]: i += 1
        else: j += 1
    return x
def per_contig(rs, w):
    d = collections.defaultdict(list)
    for t, s, e in rs: d[t].append((s, e))
    return {t: minus(union(v), int(w[2]), int(w[3])) if t == w[1] else union(v) for t, v in d.items()}
T = open(f"{OUT}/totals.scaffold-mass.tsv", "w")
T.write("kind\tmethod\twindows\twindows_with_nonself_rows\trows\trow_bp\tother_chr_rows\tother_chr_bp\tother_chr_rows_lt10kb_bp\tquery_wall_sum_s\n")
R = open(f"{OUT}/recall_fastga.scaffold-mass.tsv", "w")
R.write("kind\tmethod\tclass\tmethod_bp\tfastga_bp\tshared_bp\tprecision\trecall\n")
H = open(f"{OUT}/per_haplotype.scaffold-mass.tsv", "w")
H.write("kind\thaplotype\tspecies\t" + "\t".join(f"{m}_rows\t{m}_bp" for m in M) + "\n")
for kind in KINDS:
    idx = [i for i, w in enumerate(win) if w[4] == kind]
    for m in M:
        rs = [(i, r) for i in idx for r in rows[m][i]]
        other = [(t, s, e) for i, (t, s, e) in rs if chrom(t) != chrom(win[i][1])]
        nonself = sum(any(not (t == win[i][1] and s < int(win[i][3]) and e > int(win[i][2])) for t, s, e in rows[m][i]) for i in idx)
        ws = f"{sum(wall(m, i) for i in idx):.1f}" if m != "fastga" else "NA"
        T.write(f"{kind}\t{m}\t{len(idx)}\t{nonself}\t{len(rs)}\t{sum(e-s for _, (t, s, e) in rs)}\t{len(other)}\t{sum(e-s for t, s, e in other)}\t{sum(e-s for t, s, e in other if e-s < 10000)}\t{ws}\n")
        if m == "fastga": continue
        acc = collections.Counter()
        for i in idx:
            A, B = per_contig(rows[m][i], win[i]), per_contig(rows["fastga"][i], win[i])
            for c in set(A) | set(B):
                k = "same" if chrom(c) == chrom(win[i][1]) else "other"
                for cl in (k, "all", ("cer_" if hap(c) in CER else "noncer_") + k):
                    a, b = A.get(c, []), B.get(c, [])
                    acc[cl, "m"] += L(a); acc[cl, "t"] += L(b); acc[cl, "x"] += inter(a, b)
        for cl in ("all", "same", "other", "cer_same", "noncer_same", "cer_other", "noncer_other"):
            p = acc[cl, "x"] / acc[cl, "m"] if acc[cl, "m"] else float("nan"); r = acc[cl, "x"] / acc[cl, "t"] if acc[cl, "t"] else float("nan")
            R.write(f"{kind}\t{m}\t{cl}\t{acc[cl,'m']}\t{acc[cl,'t']}\t{acc[cl,'x']}\t{p:.3f}\t{r:.3f}\n")
    acc = {m: collections.Counter() for m in M}
    for m in M:
        for i in idx:
            for t, s, e in rows[m][i]: acc[m][hap(t), "n"] += 1; acc[m][hap(t), "bp"] += e - s
    extra = {h for m in acc for h, _ in acc[m]} - set(HAPS)
    assert not extra, extra
    for h in HAPS:
        H.write(f"{kind}\t{h}\t{'cerevisiae' if h in CER else 'other'}\t" + "\t".join(f"{acc[m][h,'n']}\t{acc[m][h,'bp']}" for m in M) + "\n")
    log(f"{kind}: {len(idx)} windows, rows " + ", ".join(f"{m} {sum(len(rows[m][i]) for i in idx)}" for m in M))
log("done")
