#!/usr/bin/env python3
"""Score kept calls (17-opt-grid.py --dump TSVs: contig, start, end, donor; several files = their union) against the marker runs of
31-pertruth.py, on AHL#0, AIE#0, AVB#0, CPG_1a#0: runs found (a S. paradoxus call overlaps the run), bp recall (S. paradoxus call bp
inside runs over run bp), false bp (call bp of any donor outside every run, interior or within 30 kb of a contig end).
Usage: 33-runscore.py RUNS_TSV FAI MISSED_OUT KEPT_TSV... > per-haplotype TSV"""
import csv, sys, time
from collections import defaultdict
RUNS, FAI, MISSED = sys.argv[1:4]
END = 30000
log = lambda m: print(time.strftime("[%Y-%m-%d %H:%M:%S %Z] ") + m, file=sys.stderr, flush=True)
H = ["AHL", "AIE", "AVB", "CPG_1a"]
def merge(iv):
    out = []
    for a, b in sorted(iv):
        if out and a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return out
def ovl(x, y):  # bp of merged x covered by merged y
    n, j = 0, 0
    for a, b in x:
        while j < len(y) and y[j][1] <= a:
            j += 1
        k = j
        while k < len(y) and y[k][0] < b:
            n += max(0, min(b, y[k][1]) - max(a, y[k][0])); k += 1
    return n
flen = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(FAI)}
runs = [r for r in csv.DictReader(open(RUNS), delimiter="\t")]
sp, allc = defaultdict(list), defaultdict(list)
for f in sys.argv[4:]:
    n = 0
    for l in open(f):
        c, a, b, d = l.rstrip("\n").split("\t")
        if c.split("#")[0] not in H:
            continue
        allc[c].append((int(a), int(b))); n += 1
        if d == "Sp":
            sp[c].append((int(a), int(b)))
    log("%s: %d calls on the four Alpechin haplotypes" % (f, n))
sp = {c: merge(v) for c, v in sp.items()}; allc = {c: merge(v) for c, v in allc.items()}
print("haplotype\truns_found\truns\trun_bp\tbp_recall\tfalse_int_bp\tfalse_end_bp")
tot = defaultdict(int)
mo = open(MISSED, "w")
mo.write("haplotype\thap_contig\thap_start\thap_end\tlength\tsp_markers\tdbvpg_contig\tdbvpg_start\tdbvpg_end\tsegments\n")
for h in H:
    rr = [r for r in runs if r["haplotype"] == h]
    rv = defaultdict(list)
    for r in rr:
        rv[r["hap_contig"]].append((int(r["hap_start"]), int(r["hap_end"])))
    rv = {c: merge(v) for c, v in rv.items()}
    found = 0
    for r in rr:
        a, b = int(r["hap_start"]), int(r["hap_end"])
        if ovl([[a, b]], sp.get(r["hap_contig"], [])) > 0:
            found += 1
        else:
            mo.write("\t".join([h, r["hap_contig"], r["hap_start"], r["hap_end"], str(b - a), r["sp_markers"], r["dbvpg_contig"], r["dbvpg_start"], r["dbvpg_end"], r["segments"]]) + "\n")
    rbp = sum(b - a for v in rv.values() for a, b in v)
    rec = sum(ovl(v, sp.get(c, [])) for c, v in rv.items())
    fe = fi = 0
    for c, v in allc.items():
        if c.split("#")[0] != h:
            continue
        z = merge([(0, min(END, flen[c])), (max(0, flen[c] - END), flen[c])])
        out = sum(b - a for a, b in v) - ovl(v, rv.get(c, []))
        vz = merge([(max(a, u), min(b, x)) for a, b in v for u, x in z if min(b, x) > max(a, u)])
        oz = sum(b - a for a, b in vz) - ovl(vz, rv.get(c, []))
        fe += oz; fi += out - oz
    print("\t".join(map(str, [h, found, len(rr), rbp, "%.4f" % (rec / rbp), fi, fe])))
    for k, v in (("found", found), ("runs", len(rr)), ("rbp", rbp), ("rec", rec), ("fi", fi), ("fe", fe)):
        tot[k] += v
print("\t".join(map(str, ["all4", tot["found"], tot["runs"], tot["rbp"], "%.4f" % (tot["rec"] / tot["rbp"]), tot["fi"], tot["fe"]])))
