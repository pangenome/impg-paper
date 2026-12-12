#!/usr/bin/env python3
"""Main table of the paper (user 2026-12-12): rule (c), nearest species, on truth A: the AIS S. kudriavzevii regions of ScRAP (58-ais-score.py)
and the 173 D'Angiolo intervals confirmed by Peter et al. 2018 (33-runscore.py), per alignment, from the 62-ladder.sh outputs (configuration c).
Usage: 64-final-rulec.py LADDER_DIR OUT_TSV VARIANT...   (def, hs11, wfmash70)"""
import csv, os, sys, time
LD, OUT = sys.argv[1:3]; VS = sys.argv[3:]
log = lambda m: print(time.strftime("[%Y-%m-%d %H:%M:%S %Z] ") + m, file=sys.stderr, flush=True)
NAME = {"def": "default", "hs11": "hs11", "wfmash70": "wfmash70"}
rows = []
for v in VS:
    for r in csv.DictReader(open(os.path.join(LD, "c_%s_ais.ais.score.tsv" % v)), delimiter="\t"):
        if r["region"] == "all":
            fnd, of = r["found"].split(" of ")
            rows.append(["AIS S. kudriavzevii (ScRAP)", NAME[v], "AIS#1+AIS#2", fnd, of, r["region_bp"], r["recall"], r["false_interior_bp"], r["false_end30kb_bp"]])
        else:
            rows.append(["AIS S. kudriavzevii (ScRAP)", NAME[v], r["region"], "1" if r["found"] == "yes" else "0", "1", r["region_bp"], r["recall"], "", ""])
    for r in csv.DictReader(open(os.path.join(LD, "c_%s_ctl.confirmed.score.tsv" % v)), delimiter="\t"):
        rows.append(["D'Angiolo confirmed by Peter 2018", NAME[v], r["haplotype"], r["runs_found"], r["runs"], r["run_bp"], r["bp_recall"], r["false_int_bp"], r["false_end_bp"]])
with open(OUT, "w") as o:
    o.write("\t".join(["truth", "alignment", "set", "found", "of", "truth_bp", "bp_recall", "false_interior_bp", "false_end30kb_bp"]) + "\n")
    for r in rows:
        o.write("\t".join(r) + "\n")
log("wrote %s, rule (c), %d rows, alignments %s" % (OUT, len(rows), " ".join(VS)))
