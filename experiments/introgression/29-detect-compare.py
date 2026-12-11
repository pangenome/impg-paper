#!/usr/bin/env python3
"""Compare detection on the four Alpechin haplotypes between alignment or BEDPE variants (each a directory of ctl.UNTANGLE.tsv grid files).
For each variant: the configuration with the highest all4_bp_recall, the one with the most all4_found, and fixed reference configurations.
Usage: 29-detect-compare.py OUT_TSV LABEL=GRID_DIR [LABEL=GRID_DIR ...]"""
import csv, glob, sys
KEYS = ["untangle", "mode", "metric", "scref", "mind", "margin", "bridge", "minlen"]
COLS = ["all4_found", "all4_bp_recall", "all4_false_int_bp", "all4_false_end_bp", "all4_found_<2kb", "all4_found_2-5kb", "all4_found_5-10kb",
        "all4_found_>=10kb", "all4_found_interior", "all4_found_terminal", "ctl_ref_kept_bp", "ctl_CPI_kept_bp"]
REF = {"default": ["w1k", "all", "jaccard", "best", "none", "0.1", "5000", "10000"],
       "clade_id95_2kb": ["w1k", "clade", "jaccard", "best", "identity:0.95", "0.1", "5000", "2000"],
       "clade_id90_w1k_1kb": ["w1k", "clade", "jaccard", "best", "identity:0.9", "0.1", "10000", "1000"],
       "all_median_id90_1kb": ["w1k", "all", "jaccard", "median", "identity:0.9", "0.02", "0", "1000"],
       "all_id95_w1k_1kb": ["w1k", "all", "jaccard", "best", "identity:0.95", "0.1", "10000", "1000"]}
out = open(sys.argv[1], "w")
out.write("variant\tchoice\t" + "\t".join(KEYS + COLS) + "\n")
for arg in sys.argv[2:]:
    lab, d = arg.split("=", 1)
    rows = []
    for f in sorted(glob.glob(d + "/ctl.*.tsv")):
        rows += list(csv.DictReader(open(f), delimiter="\t"))
    if not rows:
        raise SystemExit("no grid files in %s" % d)
    fl = lambda r, c: float(r[c])
    fb = lambda r: fl(r, "all4_false_int_bp") + fl(r, "all4_false_end_bp")
    picks = [("max_bp_recall", max(rows, key=lambda r: (fl(r, "all4_bp_recall"), fl(r, "all4_found"), -fb(r)))),
             ("max_found", max(rows, key=lambda r: (fl(r, "all4_found"), fl(r, "all4_bp_recall"), -fb(r))))]
    idx = {tuple(r[k] for k in KEYS): r for r in rows}
    picks += [(n, idx[tuple(v)]) for n, v in REF.items() if tuple(v) in idx]
    for n, r in picks:
        out.write("%s\t%s\t" % (lab, n) + "\t".join(r.get(c, "NA") for c in KEYS + COLS) + "\n")
    print("%s: %d configurations; max bp recall %s (found %s, false int %s, end %s)" % (lab, len(rows), picks[0][1]["all4_bp_recall"],
          picks[0][1]["all4_found"], picks[0][1]["all4_false_int_bp"], picks[0][1]["all4_false_end_bp"]))
