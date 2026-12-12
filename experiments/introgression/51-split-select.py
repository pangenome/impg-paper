#!/usr/bin/env python3
"""Rule (b), cross-strain split on the published truth (README "Published truth"): from a 17-opt-grid.py --runs grid with per-haplotype
columns, the bp F1 of every configuration on each haplotype pair, F1 = 2 TP / (2 TP + FN + FP) (TP S. paradoxus call bp inside the
intervals, FN interval bp without such a call, FP call bp of any donor outside every interval); per split, the best configuration on the
tuning pair (ties: more intervals found, then fewer FP), frozen, and its score on the test pair.
Usage: 51-split-select.py GRID_TSV FULL_OUT_TSV > SELECTED_TSV"""
import csv, sys, time
GRID, FULL = sys.argv[1:3]
log = lambda m: print(time.strftime("[%Y-%m-%d %H:%M:%S %Z] ") + m, file=sys.stderr, flush=True)
CFG = ["mode", "metric", "scref", "mind", "margin", "bridge", "minlen"]
PAIRS = {"AHL+AIE": ["AHL", "AIE"], "AVB+CPG_1a": ["AVB", "CPG_1a"]}
SPLITS = [("split1", "AHL+AIE", "AVB+CPG_1a"), ("split2", "AVB+CPG_1a", "AHL+AIE")]
def score(r, hs):
    tp = sum(int(r["runs_rec_bp_" + h]) for h in hs); bp = sum(int(r["runs_bp_" + h]) for h in hs)
    fi = sum(int(r["runs_false_int_bp_" + h]) for h in hs); fe = sum(int(r["runs_false_end_bp_" + h]) for h in hs)
    return {"found": sum(int(r["runs_found_" + h]) for h in hs), "n": sum(int(r["runs_n_" + h]) for h in hs), "bp_recall": tp / bp,
            "false_int_bp": fi, "false_end_bp": fe, "f1": 2 * tp / (2 * tp + (bp - tp) + fi + fe)}
rows = list(csv.DictReader(open(GRID), delimiter="\t"))
log("%s: %d configurations" % (GRID, len(rows)))
S = [{p: score(r, hs) for p, hs in PAIRS.items()} for r in rows]
with open(FULL, "w") as f:
    cols = ["%s_%s" % (p, k) for p in PAIRS for k in ("found", "n", "bp_recall", "false_int_bp", "false_end_bp", "f1")]
    f.write("\t".join(CFG + cols) + "\n")
    for r, s in zip(rows, S):
        f.write("\t".join([r[c] for c in CFG] + ["%.6f" % s[p][k] if isinstance(s[p][k], float) else str(s[p][k]) for p in PAIRS for k in ("found", "n", "bp_recall", "false_int_bp", "false_end_bp", "f1")]) + "\n")
print("split\ttune\ttest\t" + "\t".join(CFG) + "\tset\tfound\tn\tbp_recall\tfalse_int_bp\tfalse_end_bp\tf1\tties_at_best_f1")
for name, tu, te in SPLITS:
    i = max(range(len(rows)), key=lambda j: (S[j][tu]["f1"], S[j][tu]["found"], -(S[j][tu]["false_int_bp"] + S[j][tu]["false_end_bp"])))
    ties = sum(1 for s in S if s[tu]["f1"] == S[i][tu]["f1"])
    for st, p in (("tune", tu), ("test", te)):
        s = S[i][p]
        print("\t".join([name, tu, te] + [rows[i][c] for c in CFG] + [st, str(s["found"]), str(s["n"]), "%.4f" % s["bp_recall"], str(s["false_int_bp"]), str(s["false_end_bp"]), "%.4f" % s["f1"], str(ties)]))
    log("%s: tuned on %s, best %s, F1 %.4f (%d configurations at that F1); test on %s: found %d of %d, F1 %.4f" %
        (name, tu, ",".join(rows[i][c] for c in CFG), S[i][tu]["f1"], ties, te, S[i][te]["found"], S[i][te]["n"], S[i][te]["f1"]))
