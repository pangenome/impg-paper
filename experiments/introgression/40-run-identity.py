#!/usr/bin/env python3
"""Per marker run: median over the untangle windows overlapping the run of the best identity to a non-Alpechin S. cerevisiae haplotype
and of the best identity to a S. paradoxus haplotype (0 when the window has no such row), and which is higher.
Usage: 40-run-identity.py RUNS_TSV UNTANGLE_DIR SPECIES CLADES OUT_TSV"""
import csv, statistics, sys, time
from collections import defaultdict, Counter
RUNS, UD, SPF, CLF, OUT = sys.argv[1:6]
log = lambda m: print(time.strftime("[%Y-%m-%d %H:%M:%S %Z] ") + m, file=sys.stderr, flush=True)
hap = lambda n: "#".join(n.split("#")[:2])
sp = {l.split("\t")[0]: l.rstrip("\n").split("\t")[1] for l in open(SPF)}
clade = dict(l.rstrip("\n").split("\t") for l in open(CLF))
runs = list(csv.DictReader(open(RUNS), delimiter="\t"))
byc = defaultdict(list)
for i, r in enumerate(runs):
    byc[r["hap_contig"]].append((int(r["hap_start"]), int(r["hap_end"]), i))
win = defaultdict(lambda: defaultdict(lambda: [0.0, 0.0]))  # run -> window -> [best Sc, best Sp]
for q in sorted({hap(c) for c in byc}):
    st = clade[q.split("#")[0]]
    for l in open("%s/%s.bedpe" % (UD, q.replace("#", "-"))):
        if l[0] == "#":
            continue
        f = l.split("\t")
        if f[0] not in byc:
            continue
        h = hap(f[3]); a, b = int(f[1]), int(f[2])
        s = sp[h]
        k = 1 if "paradoxus" in s else 0 if ("cerevisiae" in s and clade.get(h.split("#")[0]) != st) else None
        if k is None:
            continue
        for x, y, i in byc[f[0]]:
            if a < y and b > x:
                w = win[i][a]
                w[k] = max(w[k], float(f[10]))
out = open(OUT, "w")
out.write("haplotype\thap_contig\thap_start\thap_end\tsp_markers\twindows\tmedian_sc_identity\tmedian_sp_identity\tcloser\n")
n = Counter()
for i, r in enumerate(runs):
    v = list(win[i].values())
    msc = statistics.median(x[0] for x in v) if v else 0.0
    msp = statistics.median(x[1] for x in v) if v else 0.0
    cl = "none" if not v else "sc" if msc > msp else "sp" if msp > msc else "tie"
    n[cl] += 1
    out.write("\t".join(map(str, [r["haplotype"], r["hap_contig"], r["hap_start"], r["hap_end"], r["sp_markers"], len(v), "%.4f" % msc, "%.4f" % msp, cl])) + "\n")
log("%s: %d runs, closer to: %s" % (RUNS, len(runs), dict(n)))
