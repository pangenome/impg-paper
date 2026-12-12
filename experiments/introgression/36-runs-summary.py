#!/usr/bin/env python3
"""Summarize run-scored grids (35-runs-grid.sh): per untangle set the configuration with the most runs found (then bp recall, then fewer
false bp), the overall top 30, and the Pareto front of runs found against false bp (interior + end).
Usage: 36-runs-summary.py GRID_DIR OUT_DIR"""
import csv, glob, os, sys
G, O = sys.argv[1:3]
os.makedirs(O, exist_ok=True)
K = ["untangle", "mode", "metric", "scref", "mind", "margin", "bridge", "minlen"]
C = ["runs_found", "runs_n", "runs_bp_recall", "runs_false_int_bp", "runs_false_end_bp", "runs_found_AHL", "runs_found_AIE", "runs_found_AVB", "runs_found_CPG_1a"]
rows = []
for f in sorted(glob.glob(G + "/*.tsv")):
    rows += list(csv.DictReader(open(f), delimiter="\t"))
for r in rows:
    r["false"] = int(r["runs_false_int_bp"]) + int(r["runs_false_end_bp"])
key = lambda r: (int(r["runs_found"]), float(r["runs_bp_recall"]), -r["false"])
def write(name, rs):
    with open(os.path.join(O, name), "w") as w:
        w.write("\t".join(K + C) + "\n")
        for r in rs:
            w.write("\t".join(str(r[k]) for k in K + C) + "\n")
best = {}
for r in rows:
    if r["untangle"] not in best or key(r) > key(best[r["untangle"]]):
        best[r["untangle"]] = r
write("best_per_untangle.tsv", sorted(best.values(), key=key, reverse=True))
write("top30.tsv", sorted(rows, key=key, reverse=True)[:30])
front, bf = [], -1
for r in sorted(rows, key=lambda r: (r["false"], -int(r["runs_found"]), -float(r["runs_bp_recall"]))):
    if int(r["runs_found"]) > bf:
        front.append(r); bf = int(r["runs_found"])
write("pareto.tsv", front)
print("%d configurations in %d grid files" % (len(rows), len(best)))
for r in sorted(best.values(), key=key, reverse=True):
    print(" ".join(r[k] for k in K), "|", " ".join(str(r[c]) for c in C))
