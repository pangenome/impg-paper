#!/usr/bin/env python3
"""Final tables of the introgression test (user decisions 2026-12-11: strict-marker truth in the main text, D'Angiolo-marker truth in
the supplement; detection with the impg align default of impg 6546e0a, FastGA -H -f2 and 1:1, untangle -w 100, clade identity k5 identity:0.9 0.2
5 kb 0, which replaced hs11 -w 100 on 2026-12-12 under the user rule "matches or beats hs11 on the strict truth"; hs11 -w 100 and the baseline as comparison). Reads the committed results, writes results/final/.
Usage: 44-final-tables.py RESULTS_DIR"""
import csv, os, sys, time
from collections import defaultdict
R = sys.argv[1]; O = R + "/final"; os.makedirs(O, exist_ok=True)
log = lambda m: print("[%s] %s" % (time.strftime("%F %T %Z"), m), file=sys.stderr)
rd = lambda p: list(csv.DictReader(open(p), delimiter="\t"))
def wr(name, head, rows):
    with open("%s/%s" % (O, name), "w") as f:
        f.write("\t".join(head) + "\n")
        for r in rows: f.write("\t".join(map(str, r)) + "\n")
    log("wrote %s/%s: %d rows" % (O, name, len(rows)))
TRUTH = {"strict": "detect/pertruth_strict", "dangiolo": "detect/pertruth"}
CALLERS = ("default_w100", "hs11_w100", "baseline_fastga_w1k")
SCORE = {(c, t): "%s/runs/final/%s.%s.score.tsv" % (R, f, os.path.basename(d)) for c, f in (("default_w100", "def_w100"), ("hs11_w100", "hs11_w100")) for t, d in TRUTH.items()}
SCORE.update({("baseline_fastga_w1k", t): "%s/%s/baseline.score.tsv" % (R, d) for t, d in TRUTH.items()})
H = ["truth", "caller", "haplotype", "runs", "runs_found", "run_bp", "bp_recall", "false_interior_bp", "false_end30kb_bp"]
def score_rows(t):
    return [[t, c, r["haplotype"], r["runs"], r["runs_found"], r["run_bp"], r["bp_recall"], r["false_int_bp"], r["false_end_bp"]]
            for c in CALLERS for r in rd(SCORE[(c, t)])]
wr("supp_built_by_us_strict_detection.tsv", H, score_rows("strict"))
wr("supp_built_by_us_dangiolo_markers_detection.tsv", H, score_rows("dangiolo"))
# every alignment variant and window, best configuration per untangle set, both truths
rows = []
for t, d in (("strict", "pertruth_strict"), ("dangiolo", "pertruth")):
    for r in rd("%s/runs/rsummary_%s/best_per_untangle.tsv" % (R, d)):
        rows.append([t, r["untangle"], " ".join(r[k] for k in ("mode", "metric", "scref", "mind", "margin", "bridge", "minlen")),
                     r["runs_found"], r["runs_n"], r["runs_bp_recall"], r["runs_false_int_bp"], r["runs_false_end_bp"]])
wr("supp_built_by_us_all_sets.tsv", ["truth", "untangle_set", "best_configuration", "runs_found", "runs", "bp_recall", "false_interior_bp", "false_end30kb_bp"], rows)
# the two truths per haplotype
st = defaultdict(list)
for r in rd(R + "/detect/pertruth_strict/runs.tsv"): st[r["hap_contig"]].append((int(r["hap_start"]), int(r["hap_end"])))
rows = []
for h in ("AHL", "AIE", "AVB", "CPG_1a"):
    dr = [r for r in rd(R + "/detect/pertruth/runs.tsv") if r["haplotype"] == h]
    sr = [r for r in rd(R + "/detect/pertruth_strict/runs.tsv") if r["haplotype"] == h]
    sup = sum(any(a < int(r["hap_end"]) and b > int(r["hap_start"]) for a, b in st[r["hap_contig"]]) for r in dr)
    k = {t: defaultdict(int) for t in TRUTH}
    for t, d in TRUTH.items():
        for r in rd("%s/%s/strain_compare.tsv" % (R, d)):
            if r["haplotype"] == h: k[t][r["kind"]] += 1
    hom = lambda t: k[t]["dangiolo hom_sp, run"] + k[t]["dangiolo hom_sp, no run"]
    rows.append([h, len(sr), sum(int(r["dbvpg_end"]) - int(r["dbvpg_start"]) for r in sr), len(dr), sum(int(r["dbvpg_end"]) - int(r["dbvpg_start"]) for r in dr),
                 sup, hom("strict"), k["strict"]["dangiolo hom_sp, run"], k["dangiolo"]["dangiolo hom_sp, run"], k["strict"]["run, dangiolo none"], k["dangiolo"]["run, dangiolo none"]])
wr("supp_built_by_us_truths.tsv", ["haplotype", "strict_runs", "strict_run_bp_dbvpg", "dangiolo_runs", "dangiolo_run_bp_dbvpg", "dangiolo_runs_with_strict_run",
                       "dangiolo_hom_sp_intervals", "intervals_with_strict_run", "intervals_with_dangiolo_run", "strict_runs_outside_intervals", "dangiolo_runs_outside_intervals"], rows)
# the 26 D'Angiolo interval x haplotype pairs without a strict run, with the Table 3 segments they overlap and the main reason
t3 = rd(os.path.dirname(os.path.abspath(__file__)) + "/alpechin_dangiolo2020_table3.tsv")
REASON = {"sp_missing": "an S. paradoxus haplotype has no aligned base", "sp_disagree": "the 11 S. paradoxus haplotypes disagree",
          "sc_missing": "S288C or CPI_1c has no aligned base", "s288c_sp_base": "S288C has the S. paradoxus base", "cpi_sp_base": "CPI_1c has the S. paradoxus base",
          "strict": "fewer than 10 strict markers with the S. paradoxus base in the haplotype"}
rows = []
for r in rd(R + "/detect/pertruth_strict/strict_lost.tsv"):
    c = r["contig"].split("#")[2]; a, b = int(r["start"]), int(r["end"])
    seg = ",".join(s["id"] for s in t3 if "chr" + s["chrom"] == c and int(s["DBVPG6765_start"]) < b and int(s["DBVPG6765_end"]) > a) or "none"
    top = max(REASON, key=lambda x: int(r[x]))
    rows.append([r["haplotype"], r["contig"], a, b, r["length"], seg, r["dangiolo_markers"]] + [r[x] for x in REASON] + [REASON[top]])
wr("supp_built_by_us_strict_lost_intervals.tsv", ["haplotype", "contig", "start", "end", "length", "table3_segments", "dangiolo_markers"] + list(REASON) + ["main_reason"], rows)
