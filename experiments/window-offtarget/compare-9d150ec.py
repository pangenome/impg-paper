#!/usr/bin/env python3
"""Old (impg 9f45c01) vs new (impg 9d150ec) syng rows of the 129 S288C#0 100 kb tiles of yeast11 (fraction 0, -d 0, no -x).
Usage: compare-9d150ec.py WINDOWS_TSV FAI OLD_SYNG_DIR NEW_SYNG_DIR FASTGA_DIR OUTDIR
OLD_SYNG_DIR/<i>.rep1.bed, NEW_SYNG_DIR/<i>.bed, FASTGA_DIR/<i>.bed (impg 9f45c01 projection of the yeast11 FastGA PAF, same tiles, -d 0).
Writes OUTDIR/totals.9d150ec.tsv, per_haplotype.9d150ec.tsv, classes.9d150ec.tsv, recall_fastga.9d150ec.tsv.
Classes as in classify.py: self = query interval itself, same = same chromosome (trailing _N dropped), other = other chromosome.
Recall/precision as in syng-chain-gap/analyze.py: per tile, union of intervals per target contig, strand ignored, self subtracted, summed."""
import sys, re, collections, time
WIN, FAI, OLD, NEW, FG, OUT = sys.argv[1:7]
log = lambda m: print(f"[{time.strftime('%F %T %Z')}] {m}", file=sys.stderr, flush=True)
W = [l.rstrip("\n").split("\t") for l in open(WIN)]
tiles = [(i, w) for i, w in enumerate(W) if w[4] == "tile"]
assert len(tiles) == 129
HAPS = ["S288C#0", "ABA#0", "AIC#0", "AIS#1", "AIS#2", "CIH#1", "CBS432#0", "YPS138#0", "CR85#0", "IFO1802#0", "ZP591#0"]
CER = set(HAPS[:6])
hap = lambda c: "#".join(c.split("#")[:2])
chrom = lambda c: re.sub(r"_\d+$", "", c.split("#")[2])
queried = sum(int(w[3]) - int(w[2]) for _, w in tiles)
paths = {"old_9f45c01": lambda i: f"{OLD}/{i}.rep1.bed", "new_9d150ec": lambda i: f"{NEW}/{i}.bed", "fastga_9f45c01": lambda i: f"{FG}/{i}.bed"}
rows = {m: {i: [(t, int(s), int(e)) for t, s, e in (l.split("\t")[:3] for l in open(f(i)) if l.strip())] for i, _ in tiles} for m, f in paths.items()}
for m in rows: log(f"{m}: {sum(map(len, rows[m].values()))} rows")
def cls(t, s, e, w):
    if t == w[1] and s < int(w[3]) and e > int(w[2]): return "self"
    return "same" if chrom(t) == chrom(w[1]) else "other"
with open(f"{OUT}/totals.9d150ec.tsv", "w") as o:
    o.write("method\trows\trow_bp\tqueried_bp\tratio\n")
    for m in rows:
        bp = sum(e - s for i, _ in tiles for _, s, e in rows[m][i]); n = sum(len(rows[m][i]) for i, _ in tiles)
        o.write(f"{m}\t{n}\t{bp}\t{queried}\t{bp/queried:.2f}\n")
with open(f"{OUT}/per_haplotype.9d150ec.tsv", "w") as o:
    o.write("haplotype\tspecies\t" + "\t".join(f"{m}_rows\t{m}_bp" for m in rows) + "\n")
    acc = {m: collections.Counter() for m in rows}
    for m in rows:
        for i, _ in tiles:
            for t, s, e in rows[m][i]: acc[m][hap(t), "n"] += 1; acc[m][hap(t), "bp"] += e - s
    for h in HAPS:
        o.write(f"{h}\t{'cerevisiae' if h in CER else 'other'}\t" + "\t".join(f"{acc[m][h,'n']}\t{acc[m][h,'bp']}" for m in rows) + "\n")
    extra = {h for m in acc for h, _ in acc[m]} - set(HAPS)
    assert not extra, extra
with open(f"{OUT}/classes.9d150ec.tsv", "w") as o:
    o.write("method\tspecies\tclass\trows\tbp\n")
    for m in rows:
        c = collections.Counter()
        for i, w in tiles:
            for t, s, e in rows[m][i]:
                k = ("cerevisiae" if hap(t) in CER else "other", cls(t, s, e, w)); c[k + ("n",)] += 1; c[k + ("bp",)] += e - s
        for sp in ("cerevisiae", "other"):
            for k in ("self", "same", "other"): o.write(f"{m}\t{sp}\t{k}\t{c[sp,k,'n']}\t{c[sp,k,'bp']}\n")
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
with open(f"{OUT}/recall_fastga.9d150ec.tsv", "w") as o:
    o.write("method\tclass\tmethod_bp\tfastga_bp\tshared_bp\tprecision\trecall\n")
    for m in ("old_9f45c01", "new_9d150ec"):
        acc = collections.Counter()
        for i, w in tiles:
            A, B = per_contig(rows[m][i], w), per_contig(rows["fastga_9f45c01"][i], w)
            for c in set(A) | set(B):
                k = "same" if chrom(c) == chrom(w[1]) else "other"
                for cl in (k, "all", ("cer_" if hap(c) in CER else "noncer_") + k):
                    a, b = A.get(c, []), B.get(c, [])
                    acc[cl, "m"] += L(a); acc[cl, "t"] += L(b); acc[cl, "x"] += inter(a, b)
        for cl in ("all", "same", "other", "cer_same", "noncer_same", "cer_other", "noncer_other"):
            p = acc[cl, "x"] / acc[cl, "m"] if acc[cl, "m"] else float("nan"); r = acc[cl, "x"] / acc[cl, "t"] if acc[cl, "t"] else float("nan")
            o.write(f"{m}\t{cl}\t{acc[cl,'m']}\t{acc[cl,'t']}\t{acc[cl,'x']}\t{p:.3f}\t{r:.3f}\n")
log("done")
