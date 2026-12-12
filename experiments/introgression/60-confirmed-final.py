#!/usr/bin/env python3
"""Main table of the confirmed truth (README "Confirmed truth"): Part 1, the AIS S. kudriavzevii regions of ScRAP (58-ais-score.py
outputs), and Part 2, the D'Angiolo intervals confirmed by Peter et al. 2018 (52-published-report.py main table on the confirmed set),
for the impg align default, hs11 and wfmash70 at untangle -w 100, rule (a) and the frozen rule (b).
Usage: 60-confirmed-final.py CONFIRMED_MAIN AIS_SCORE_DIR OUT_TSV VARIANT...   (def, hs11, wfmash70)"""
import csv, os, sys, time
CM, AD, OUT = sys.argv[1:4]; VS = sys.argv[4:]
log = lambda m: print(time.strftime("[%Y-%m-%d %H:%M:%S %Z] ") + m, file=sys.stderr, flush=True)
NAME = {"def": "default", "hs11": "hs11", "wfmash70": "wfmash70"}
H = ["truth", "alignment", "rule", "set", "found", "of", "truth_bp", "bp_recall", "false_interior_bp", "false_end30kb_bp"]
rows = []
for v in VS:
    for rule, f in (("a", "rulea_%s"), ("b_split1", "ruleb_split1_%s"), ("b_split2", "ruleb_split2_%s")):
        p = os.path.join(AD, (f % v) + ".tsv")
        for r in csv.DictReader(open(p), delimiter="\t"):
            if r["region"] == "all":
                fnd, of = r["found"].split(" of ")
                rows.append(["AIS S. kudriavzevii (ScRAP)", NAME[v], rule, "AIS#1+AIS#2", fnd, of, r["region_bp"], r["recall"], r["false_interior_bp"], r["false_end30kb_bp"]])
            else:
                rows.append(["AIS S. kudriavzevii (ScRAP)", NAME[v], rule, r["region"], "1" if r["found"] == "yes" else "0", "1", r["region_bp"], r["recall"], "", ""])
for r in csv.DictReader(open(CM), delimiter="\t"):
    if r["alignment"] not in [NAME[v] for v in VS]:
        continue
    rows.append(["D'Angiolo confirmed by Peter 2018", r["alignment"], r["rule"], r["haplotype"], r["intervals_found"], r["intervals"],
                 r["interval_bp_in_haplotype"], r["bp_recall"], r["false_interior_bp"], r["false_end30kb_bp"]])
with open(OUT, "w") as o:
    o.write("\t".join(H) + "\n")
    for r in rows:
        o.write("\t".join(r) + "\n")
log("wrote %s, %d rows" % (OUT, len(rows)))
