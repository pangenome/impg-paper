#!/usr/bin/env python3
"""Detection on the four Alpechin haplotypes together (user, 2026-12-11: maximize detection, no train/test split).
Reads the joined grid (21-opt-summary.py grid.tsv) and writes OUT_DIR/detect.top.tsv (best 30 by all4_bp_recall and by all4_found),
detect.pareto.bp.tsv and detect.pareto.found.tsv (configurations not beaten on recall and on false bp = all4_false_int_bp + all4_false_end_bp).
Prints the best configuration by all4_bp_recall, then all4_found, then fewer false bp.
Usage: 24-detect-summary.py GRID_TSV OUT_DIR"""
import csv, os, sys
KEYS = ["untangle", "mode", "metric", "scref", "mind", "margin", "bridge", "minlen"]
grid, odir = sys.argv[1], sys.argv[2]
os.makedirs(odir, exist_ok=True)
rows = list(csv.DictReader(open(grid), delimiter="\t"))
cols = list(rows[0].keys())
for r in rows:
    r["all4_false_bp"] = str(int(r["all4_false_int_bp"]) + int(r["all4_false_end_bp"]))
cols.insert(len(KEYS), "all4_false_bp")
f = lambda r, c: float(r[c])


def write(name, rs):
    with open("%s/%s" % (odir, name), "w") as out:
        out.write("\t".join(cols) + "\n")
        for r in rs:
            out.write("\t".join(r[c] for c in cols) + "\n")


def pareto(key):
    out, low = [], None
    for r in sorted(rows, key=lambda r: (-f(r, key), f(r, "all4_false_bp"))):
        if low is None or f(r, "all4_false_bp") < low:
            out.append(r)
            low = f(r, "all4_false_bp")
    return out


top = sorted(rows, key=lambda r: (-f(r, "all4_bp_recall"), -f(r, "all4_found"), f(r, "all4_false_bp")))
write("detect.top.tsv", top[:30] + sorted(rows, key=lambda r: (-f(r, "all4_found"), -f(r, "all4_bp_recall"), f(r, "all4_false_bp")))[:30])
write("detect.pareto.bp.tsv", pareto("all4_bp_recall"))
write("detect.pareto.found.tsv", pareto("all4_found"))
b = top[0]
print("best by all4_bp_recall: %s | found %s of 114, bp recall %s, false int %s bp, false end %s bp" % (
    " ".join(b[k] for k in KEYS), b["all4_found"], b["all4_bp_recall"], b["all4_false_int_bp"], b["all4_false_end_bp"]))
