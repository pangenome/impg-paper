#!/usr/bin/env python3
"""Final tables on the published truth (README "Published truth"): per alignment (impg align default, hs11, wfmash70) and rule ((a) fixed
a priori; (b) cross-strain held-out: AHL and AIE with the configuration tuned on AVB+CPG_1a, AVB and CPG_1a with the one tuned on AHL+AIE),
intervals found, bp recall and false bp per haplotype and in total; every missed interval with its length, its identity class and the
reason; the assembly limit (intervals without S. paradoxus-like sequence by identity); the heterozygous intervals.
Usage: 52-published-report.py PUBLISHED_DIR OUT_DIR"""
import csv, os, sys, time
from collections import defaultdict
D, O = sys.argv[1:3]; os.makedirs(O, exist_ok=True)
log = lambda m: print(time.strftime("[%Y-%m-%d %H:%M:%S %Z] ") + m, file=sys.stderr, flush=True)
rd = lambda p: list(csv.DictReader(open(p), delimiter="\t"))
H = ["AHL", "AIE", "AVB", "CPG_1a"]
AL = [("default", "def"), ("hs11", "hs11"), ("wfmash70", "wfmash70")]
HELD = {"AHL": "split2", "AIE": "split2", "AVB": "split1", "CPG_1a": "split1"}
def wr(name, head, rows):
    with open("%s/%s" % (O, name), "w") as f:
        f.write("\t".join(head) + "\n")
        for r in rows: f.write("\t".join(map(str, r)) + "\n")
    log("wrote %s/%s: %d rows" % (O, name, len(rows)))
key = lambda r: (r["hap_contig"], r["hap_start"], r["hap_end"])
iv = {key(r): r for r in rd(D + "/intervals_hom.tsv")}
idn = {v: {key(r): r for r in rd("%s/identity_hom_%s.tsv" % (D, v))} for _, v in AL}
def reason(r, v):
    if r["hap_contig"] == "unmapped":
        return "not lifted by minimap2: " + iv[key(r)]["reason"]
    i = idn[v][key(r)]
    if int(i["windows"]) == 0:
        return "no untangle window with a S. paradoxus or out-of-clade S. cerevisiae row"
    return {"sc": "S. cerevisiae closer by median identity", "tie": "tie by median identity",
            "sp": "S. paradoxus closer by median identity, no S. paradoxus call kept by the rule", "none": "no identity row"}[i["closer"]]
score, missed = [], []
for an, v in AL:
    sets = {"a": {h: ("rulea_%s" % v) for h in H}, "b_heldout": {h: "ruleb_%s_%s" % (HELD[h], v) for h in H}}
    for rule, src in sets.items():
        tot = defaultdict(float)
        for h in H:
            s = [r for r in rd("%s/%s.hom.score.tsv" % (D, src[h])) if r["haplotype"] == h][0]
            score.append([an, rule, h, s["runs_found"], s["runs"], s["run_bp"], s["bp_recall"], s["false_int_bp"], s["false_end_bp"]])
            for k in ("runs_found", "runs", "run_bp", "false_int_bp", "false_end_bp"):
                tot[k] += int(s[k])
            tot["rec"] += float(s["bp_recall"]) * int(s["run_bp"])
            for m in rd("%s/%s.hom.missed.tsv" % (D, src[h])):
                if m["haplotype"] != h: continue
                i = idn[v].get(key(m), {})
                missed.append([an, rule, h, m["dbvpg_contig"], m["dbvpg_start"], m["dbvpg_end"], int(m["dbvpg_end"]) - int(m["dbvpg_start"]),
                               m["hap_contig"], m["hap_start"], m["hap_end"], i.get("windows", "0"), i.get("median_sc_identity", "NA"),
                               i.get("median_sp_identity", "NA"), i.get("closer", "none"), reason(m, v)])
        score.append([an, rule, "all4", int(tot["runs_found"]), int(tot["runs"]), int(tot["run_bp"]), "%.4f" % (tot["rec"] / tot["run_bp"]), int(tot["false_int_bp"]), int(tot["false_end_bp"])])
wr("main_published.tsv", ["alignment", "rule", "haplotype", "intervals_found", "intervals", "interval_bp_in_haplotype", "bp_recall", "false_interior_bp", "false_end30kb_bp"], score)
wr("published_missed.tsv", ["alignment", "rule", "haplotype", "dbvpg_contig", "dbvpg_start", "dbvpg_end", "published_length", "hap_contig", "hap_start", "hap_end",
                            "windows", "median_sc_identity", "median_sp_identity", "closer", "reason"], missed)
lim = []
for an, v in AL:
    for h in H + ["all4"]:
        rr = [r for r in idn[v].values() if h == "all4" or r["haplotype"] == h]
        c = defaultdict(int)
        for r in rr: c[r["closer"] if int(r["windows"]) else "no_window"] += 1
        lim.append([an, h, len(rr), c["sp"], c["sc"], c["tie"], c["no_window"] + c["none"]])
wr("published_limit.tsv", ["alignment", "haplotype", "intervals", "sp_closer", "sc_closer", "tie", "no_window"], lim)
het = []
for an, v in AL:
    ih = {key(r): r for r in rd("%s/identity_het_%s.tsv" % (D, v))}
    for r in rd(D + "/intervals_het.tsv"):
        for rule, kf in (("a", "rulea_%s" % v), ("b_heldout", "ruleb_%s_%s" % (HELD[r["haplotype"]], v))):
            a, b = int(r["hap_start"]), int(r["hap_end"])
            calls = [l.split("\t") for l in open("%s/%s.kept.tsv" % (D, kf))]
            spbp = sum(max(0, min(b, int(c[2])) - max(a, int(c[1]))) for c in calls if c[0] == r["hap_contig"] and c[3].strip() == "Sp")
            i = ih[key(r)]
            het.append([an, rule, r["haplotype"], r["dbvpg_contig"], r["dbvpg_start"], r["dbvpg_end"], r["hap_contig"], a, b, "yes" if spbp else "no", spbp, i["median_sc_identity"], i["median_sp_identity"], i["closer"]])
wr("published_heterozygous.tsv", ["alignment", "rule", "haplotype", "dbvpg_contig", "dbvpg_start", "dbvpg_end", "hap_contig", "hap_start", "hap_end", "found", "sp_call_bp", "median_sc_identity", "median_sp_identity", "closer"], het)
