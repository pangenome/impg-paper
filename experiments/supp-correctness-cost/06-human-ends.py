"""How exact are the ends of the intervals of experiments/hprc-index/scripts/14-main.sh: impg approximate against impg exact, and the margins of Shredtools.
Per region size: rows of both modes, rows compared (both modes give the same number of intervals on the contig and strand, paired in order), equal ones, and the shift of
their ends in bp. Shredtools: regions that it answered (at least one interval), regions without an interval although it ended with exit status 0 (it skips every haplotype when the two
closest multi-MUMs lie on different sequences), and the larger of the two distances from an edge of the region to the closest multi-MUM ("left margin" and
"right margin" on its stderr, 0: the edge lies in a multi-MUM). same: regions with the same BED as in OLD_DIR, for the three programs.
Usage: python3 -I 06-human-ends.py RUN_DIR OLD_DIR OUT_TSV   (RUN_DIR has out/{approx,exact,shred} and tables/)"""
import statistics as st, sys
from collections import Counter, defaultdict
run, old, out = sys.argv[1:]
rows = [l.rstrip("\n").split("\t") for l in open(f"{run}/tables/query.shred.tsv")][1:]
def bed(p):
    d = defaultdict(list)
    for f in (l.rstrip("\n").split("\t") for l in open(p)): d[f[0], f[5]].append((int(f[1]), int(f[2])))
    return {k: sorted(v) for k, v in d.items()}
p90 = lambda v: sorted(v)[int(0.9 * (len(v) - 1))]
with open(out, "w") as o:
    o.write("region_bp\tregions\tapprox_rows\texact_rows\tcompared\tequal\tshift_median\tshift_p90\tshift_max\tshred_answered\tshred_empty\tmargin_0\tmargin_1kb_or_more\tmargin_10kb_or_more\tmargin_median\tmargin_max\tsame_approx\tsame_exact\tsame_shred\n")
    for z in sorted({int(r[1]) for r in rows}):
        ids = [r for r in rows if int(r[1]) == z]; na = ne = eq = 0; sh = []; mar = []; same = Counter()
        for r in ids:
            A, E = (bed(f"{run}/out/{s}/{r[0]}.bed") for s in ("approx", "exact")); na += sum(map(len, A.values())); ne += sum(map(len, E.values()))
            for k in A.keys() & E.keys():
                if len(A[k]) == len(E[k]):
                    for a, e in zip(A[k], E[k]): eq += a == e; sh += [abs(a[0] - e[0]), abs(a[1] - e[1])]
            if r[7] != "0": mar.append(max(int(l.split()[-1]) for l in open(f"{run}/out/shred/{r[0]}.err") if " margin: " in l))
            for s in ("approx", "exact", "shred"): same[s] += open(f"{run}/out/{s}/{r[0]}.bed").read() == open(f"{old}/out/{s}/{r[0]}.bed").read()
        o.write("\t".join(map(str, (z, len(ids), na, ne, len(sh) // 2, eq, st.median(sh), p90(sh), max(sh), len(mar), sum(r[6] == "0" and r[7] == "0" for r in ids), sum(m == 0 for m in mar), sum(m >= 1000 for m in mar), sum(m >= 10000 for m in mar), st.median(mar), max(mar), same["approx"], same["exact"], same["shred"]))) + "\n")
print("done", file=sys.stderr)
