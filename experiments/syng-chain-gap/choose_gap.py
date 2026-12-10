#!/usr/bin/env python3
"""Per gap, default mode: yeast11 (11 haplotypes) next to yeast11-cer (6 S. cerevisiae haplotypes), and the gap chosen by the rule fixed before the cer numbers:
the smallest gap where no allele (Fig. 2, SV, large SV) has more syng rows than at the largest gap (100 kb), and recall vs FastGA (same chromosome) is within 0.005 of the best gap.
Usage: choose_gap.py TABLES > TABLES/gap_choice.cer.tsv"""
import sys, csv
T = sys.argv[1]
rd = lambda f: list(csv.DictReader(open(f"{T}/{f}"), delimiter="\t"))
GAPS = [1, 500, 1000, 2000, 3000, 5000, 7500, 10000, 15000, 20000, 30000, 50000, 100000]
out = {}
for sfx, lab in (("", "yeast11"), (".cer", "cer")):
    ti = {r["method"]: r for r in rd(f"tiles{sfx}.tsv")}
    pr = {(r["method"], r["truth"], r["class"]): r for r in rd(f"precision_recall{sfx}.tsv")}
    fs = [r for r in rd(f"allele_first_split{sfx}.tsv") if r["mode"] == "default"]
    ac = {(r["set"], r["gap"]): r for r in rd(f"allele_counts{sfx}.tsv") if r["mode"] == "default"}
    rec = {g: float(pr[f"syng_default_{g}", "fastga", "same"]["recall"]) for g in GAPS}
    best = max(rec.values())
    for g in GAPS:
        m = f"syng_default_{g}"
        over = [f"{r['region']}:{r['haplotype']}" for r in fs if int(r["rows_by_gap(" + ",".join(map(str, GAPS)) + ")"].split(",")[GAPS.index(g)]) > int(r["rows_at_100000"])]
        ok = not over and rec[g] >= best - 0.005
        out.setdefault(g, {}).update({
            f"{lab}_other_Mb": ti[m]["other_Mb"], f"{lab}_recall_fastga": f"{rec[g]:.4f}", f"{lab}_precision_fastga": pr[m, "fastga", "same"]["precision"],
            f"{lab}_recall_wfmash": pr[m, "wfmash", "same"]["recall"], f"{lab}_precision_wfmash": pr[m, "wfmash", "same"]["precision"],
            f"{lab}_split_fig2/sv/sv_large": "/".join(f"{ac[k, str(g)]['split(rows>1)']}of{ac[k, str(g)]['alleles']}" for k in ("fig2", "sv", "sv_large")),
            f"{lab}_alleles_more_rows_than_100k": ",".join(over) or "none", f"{lab}_tile_wall_sum_s": ti[m]["tile_wall_sum_s"], f"{lab}_tile_wall_max_s": ti[m]["tile_wall_max_s"],
            f"{lab}_peak_rss_MB": ti[m]["peak_rss_MB"], f"{lab}_rule_ok": ok})
    chosen = next((g for g in GAPS if out[g][f"{lab}_rule_ok"]), None)
    print(f"{lab}: best recall vs FastGA {best:.4f}; chosen gap {chosen}", file=sys.stderr)
    for k in ("fastga", "wfmash"): print(f"{lab}: {k} other_Mb {ti[k]['other_Mb']}", file=sys.stderr)
cols = list(out[GAPS[0]])
print("gap\t" + "\t".join(cols))
for g in GAPS: print(f"{g}\t" + "\t".join(str(out[g][c]) for c in cols))
