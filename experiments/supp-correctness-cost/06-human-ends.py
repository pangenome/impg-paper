"""How exact are the ends of the intervals of experiments/hprc-index/scripts/14-main.sh: impg approximate against impg exact, and the margins of Shredtools. And what the merge distance changes.
Per region size: rows of both modes, rows compared (both modes give the same number of intervals on the contig, paired in order), pairs with equal ends, pairs on different strands, and the shift of
their ends in bp. Shredtools: regions that it answered (at least one interval), regions without an interval although it ended with exit status 0 (it skips every haplotype when the two
closest multi-MUMs lie on different sequences), and the larger of the two distances from an edge of the region to the closest multi-MUM ("left margin" and
"right margin" on its stderr, 0: the edge lies in a multi-MUM). OLD_DIR: the same programs with a shorter merge distance. same: regions with the same BED there, for the three programs.
bp: bases in the intervals, old: rows and bases there. We stop unless every answer is the old one after we join the intervals of a contig that lie at most D bp apart.
Usage: python3 -I 06-human-ends.py RUN_DIR OLD_DIR D OUT_TSV   (RUN_DIR has out/{approx,exact,shred} and tables/)"""
import statistics as st, sys
from collections import Counter
from itertools import groupby
run, old, D, out = sys.argv[1:]
IMPG = "approx", "exact"
rows = [l.rstrip("\n").split("\t") for l in open(f"{run}/tables/query.shred.tsv")][1:]
text = lambda d, s, i: open(f"{d}/out/{s}/{i}.bed").read()
bed = lambda *a: sorted((f[0], int(f[1]), int(f[2]), f[5]) for f in (l.split("\t") for l in text(*a).splitlines()))
contigs = lambda v: {k: list(g) for k, g in groupby(v, key=lambda x: x[0])}
p90 = lambda v: sorted(v)[int(0.9 * (len(v) - 1))]
def joined(v, d):   # whatever their strand, as impg does
    o = []
    for c, s, e, _ in v:
        if o and o[-1][0] == c and s <= o[-1][2] + d: o[-1][2] = max(o[-1][2], e)
        else: o.append([c, s, e])
    return o
with open(out, "w") as o:
    for z in sorted({int(r[1]) for r in rows}):
        ids = [r for r in rows if int(r[1]) == z]; n = Counter(); sh = []; mar = []
        for r in ids:
            b = {(d, s): bed(d, s, r[0]) for d in (run, old) for s in IMPG}; A, E = (contigs(b[run, s]) for s in IMPG)
            for k in A.keys() & E.keys():
                if len(A[k]) == len(E[k]):
                    for a, e in zip(A[k], E[k]): n["equal"] += a[1:3] == e[1:3]; n["strand"] += a[3] != e[3]; sh += [abs(a[1] - e[1]), abs(a[2] - e[2])]
            if r[7] != "0": mar.append(max(int(l.split()[-1]) for l in open(f"{run}/out/shred/{r[0]}.err") if " margin: " in l))
            for s in (*IMPG, "shred"): n["same", s] += text(run, s, r[0]) == text(old, s, r[0])
            for s in IMPG:
                assert joined(b[old, s], int(D)) == [list(x[:3]) for x in b[run, s]], (s, r[0])
                for d in (run, old): n["rows", d, s] += len(b[d, s]); n["bp", d, s] += sum(x[2] - x[1] for x in b[d, s])
        t = {"region_bp": z, "regions": len(ids), **{f"{s}_rows": n["rows", run, s] for s in IMPG}, "compared": len(sh) // 2, "equal": n["equal"], "other_strand": n["strand"], "shift_median": st.median(sh), "shift_p90": p90(sh), "shift_max": max(sh),
             "shred_answered": len(mar), "shred_empty": sum(r[6] == "0" and r[7] == "0" for r in ids), "margin_0": mar.count(0), "margin_1kb_or_more": sum(m >= 1000 for m in mar), "margin_10kb_or_more": sum(m >= 10000 for m in mar),
             "margin_median": st.median(mar), "margin_max": max(mar), **{f"same_{s}": n["same", s] for s in (*IMPG, "shred")}, **{f"{s}_bp": n["bp", run, s] for s in IMPG}, **{f"old_{s}_{k}": n[k, old, s] for k in ("rows", "bp") for s in IMPG}}
        if o.tell() == 0: o.write("\t".join(t) + "\n")
        o.write("\t".join(map(str, t.values())) + "\n")
print("done", file=sys.stderr)
