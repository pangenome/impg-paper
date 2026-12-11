#!/usr/bin/env python3
"""Per-strain comparison: our marker runs (31-pertruth.py runs.tsv, DBVPG6765#0 coordinates) against the D'Angiolo 2020 per-strain
introgressions (Extended Data Fig. 1a source data, MOESM7 FigS1a) for AHL, AIE, AVB, CPG, and caller detection of the runs outside them.
Usage: 32-strain-compare.py RUNS_TSV FIGS1A_TSV TABLE3 DBVPG_FAI OUT_DIR NAME=KEPT_TSV...
Also: per caller, call bp outside every run by distance to the nearest run (100 bp steps), interior calls far from any run, and the Table 3 segments present by markers in each haplotype and how many a kept S. paradoxus call overlaps."""
import csv, sys, time
from collections import Counter, defaultdict
RUNS, S1A, T3, FAI, O = sys.argv[1:6]
KEPT = [a.split("=", 1) for a in sys.argv[6:]]
log = lambda m: print(time.strftime("[%Y-%m-%d %H:%M:%S %Z] ") + m, file=sys.stderr, flush=True)
H = {"AHL": "AHL", "AIE": "AIE", "AVB": "AVB", "CPG_1a": "CPG"}
flen = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(FAI)}
runs = list(csv.DictReader(open(RUNS), delimiter="\t"))
da = defaultdict(list)
for r in csv.DictReader(open(S1A), delimiter="\t"):
    da[r["Strain"]].append(("DBVPG6765#0#" + r["Chromosome"], int(r["Start"]), int(r["End"]), r["DNA state"]))
t3 = [("DBVPG6765#0#chr" + r["chrom"], int(r["DBVPG6765_start"]), int(r["DBVPG6765_end"])) for r in csv.DictReader(open(T3), delimiter="\t")]
ov = lambda c, a, b, iv: [x for x in iv if x[0] == c and x[1] < b and x[2] > a]
endd = lambda c, a, b: min(a, flen[c] - b)
out = open(O + "/strain_compare.tsv", "w")
out.write("haplotype\tkind\tcontig\tstart\tend\tlength\tsp_markers\tdangiolo_state\tin_table3\tdist_to_end\n")
for h, s in H.items():
    mine = [(r["dbvpg_contig"], int(r["dbvpg_start"]), int(r["dbvpg_end"]), int(r["sp_markers"])) for r in runs if r["haplotype"] == h]
    hom = [x for x in da[s] if x[3] == "Homozygous S. paradoxus"]
    het = [x for x in da[s] if x[3].startswith("Heterozygous")]
    n = Counter(); bp = Counter()
    for c, a, b, m in mine:
        st = "hom_sp" if ov(c, a, b, hom) else "het" if ov(c, a, b, het) else "none"
        k = "run, dangiolo " + st
        n[k] += 1; bp[k] += b - a
        out.write("\t".join(map(str, [h, k, c, a, b, b - a, m, st, int(bool(ov(c, a, b, t3))), endd(c, a, b)])) + "\n")
    for c, a, b, st in hom:
        k = "dangiolo hom_sp, " + ("run" if ov(c, a, b, [x[:3] for x in mine]) else "no run")
        n[k] += 1; bp[k] += b - a
        out.write("\t".join(map(str, [h, k, c, a, b, b - a, "", st, int(bool(ov(c, a, b, t3))), endd(c, a, b)])) + "\n")
    log("%s: %s" % (h, ", ".join("%s %d (%d bp)" % (k, n[k], bp[k]) for k in sorted(n))))
out.close()

# segments present by markers (a run on the segment contig whose S. paradoxus markers fall in the segment), found by each caller
t3id = {"DBVPG6765#0#chr" + r["chrom"]: None for r in csv.DictReader(open(T3), delimiter="\t")}
segc = {r["id"]: "DBVPG6765#0#chr" + r["chrom"] for r in csv.DictReader(open(T3), delimiter="\t")}
for name, kf in KEPT:
    calls = defaultdict(list)
    for l in open(kf):
        f = l.rstrip("\n").split("\t")
        if f[3] == "Sp":
            calls[f[0]].append((int(f[1]), int(f[2])))
    pres, found = defaultdict(set), defaultdict(set)
    for r in runs:
        for i in r["segments"].split(","):
            if i != "-" and segc[i] == r["dbvpg_contig"]:
                pres[r["haplotype"]].add(i)
                a, b = int(r["hap_start"]), int(r["hap_end"])
                if any(x < b and y > a for x, y in calls[r["hap_contig"]]):
                    found[r["haplotype"]].add(i)
    allp = set().union(*pres.values()); allf = set().union(*found.values())
    log("%s: segments present by markers / found, per haplotype: %s; union %d / %d; present but not found: %s" % (name,
        ", ".join("%s %d/%d" % (h, len(pres[h]), len(found[h])) for h in H), len(allp), len(allf), ",".join(sorted(allp - allf))))

    # call bp outside every run, by distance to the nearest run, at 100 bp steps (haplotype coordinates)
    hl = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(FAI)}
    rr = defaultdict(list)
    for r in runs:
        rr[r["hap_contig"]].append((int(r["hap_start"]), int(r["hap_end"])))
    n = Counter(); iso = []
    for c, iv in calls.items():
        if c.split("#")[0] not in H:
            continue
        for a, b in iv:
            if not any(x < b and y > a for x, y in rr[c]) and min(a, hl[c] - b) >= 30000:
                iso.append("%s:%d-%d" % (c, a, b))
            for p in range(a, b, 100):
                if any(x <= p < y for x, y in rr[c]):
                    n["in run"] += 100; continue
                d = min([min(abs(p - x), abs(p - y)) for x, y in rr[c]] or [10 ** 9])
                n["<=5 kb from a run" if d <= 5000 else "5-20 kb from a run" if d <= 20000 else "far, <30 kb from an end" if min(p, hl[c] - p) < 30000 else "far, interior"] += 100
    log("%s: call bp by class (100 bp steps): %s; interior calls overlapping no run: %d (%s)" % (name, ", ".join("%s %d" % kv for kv in sorted(n.items())), len(iso), ", ".join(iso)))
