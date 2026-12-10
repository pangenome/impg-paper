#!/usr/bin/env python3
"""Figure: (A) other-chromosome bp projected from the 129 S288C#0 tiles, by repeat class, per method and setting;
(B) raw aligner records between different chromosomes (bp), Ty vs non-Ty, by fate in sweepga's filter.
Usage: plot.py SUMMARY_TSV RECORDS_DIR OUT_PREFIX LABEL=NAME..."""
import sys, csv
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
summ, rdir, outp, pairs = sys.argv[1], sys.argv[2], sys.argv[3], [a.split("=", 1) for a in sys.argv[4:]]
S = {r["label"]: r for r in csv.DictReader(open(summ), delimiter="\t")}
C = [("Ty/LTR", "#c0392b"), ("Y'/X/telomere", "#e69f00"), ("tRNA", "#56b4e9"), ("none", "#999999")]
fig, (a, b) = plt.subplots(1, 2, figsize=(14, 0.45 * len(pairs) + 2.2), gridspec_kw={"width_ratios": [1.5, 1]})
y = list(range(len(pairs)))[::-1]
for yy, (lb, name) in zip(y, pairs):
    left = 0
    for c, col in C:
        v = float(S[lb][f"other_{c}_Mb"]); a.barh(yy, v, left=left, color=col, edgecolor="white", lw=0.5); left += v
    a.text(left + 0.3, yy, f"{float(S[lb]['other_chrom_Mb']):.2f}", va="center", fontsize=9)
a.set_yticks(y); a.set_yticklabels([n for _, n in pairs], fontsize=10)
a.set_xlabel("other-chromosome bp of 129 S288C 100 kb tiles (Mb)", fontsize=10)
a.set_title("A. Projected rows on other chromosomes, by repeat class", loc="left", fontsize=11)
a.legend([plt.Rectangle((0, 0), 1, 1, color=col) for _, col in C], [c for c, _ in C], fontsize=9, loc="lower right", frameon=False)
a.spines[["top", "right"]].set_visible(False)
F = [("kept", "#1b9e77"), ("dropped_scaffold", "#d95f02"), ("dropped_plane_sweep", "#7570b3")]
rows = []
for al, nm in (("fastga", "FastGA"), ("fastga_f1000", "FastGA -f 1000"), ("wfmash", "wfmash"), ("wfmash_l5k_n5", "wfmash -l 5k -n 5")):
    R = {(r["dimension"], r["value"]): r for r in csv.DictReader(open(f"{rdir}/{al}.summary.tsv"), delimiter="\t")}
    for t in ("Ty", "non-Ty"):
        v = {f: sum(int(R.get(("ty_x_pair", f"{t}|{p}"), {}).get(f"{f}_bp", 0)) for p in ("other_chrom_other_hap", "other_chrom_same_hap")) for f, _ in F}
        rows.append((f"{nm}, {t}", v))
yb = list(range(len(rows)))[::-1]
for yy, (n, v) in zip(yb, rows):
    tot = sum(v.values()); left = 0
    for f, col in F:
        w = 100 * v[f] / tot if tot else 0; b.barh(yy, w, left=left, color=col, edgecolor="white", lw=0.5); left += w
    b.text(101, yy, f"{tot / 1e6:.2f} Mb" if tot else "no records", va="center", fontsize=9)
b.set_yticks(yb); b.set_yticklabels([n for n, _ in rows], fontsize=10)
b.set_xlabel("% of raw bp between different chromosomes (query side)", fontsize=10)
b.set_title("B. Fate of raw records in sweepga's filter (defaults)", loc="left", fontsize=11)
if any(v["dropped_plane_sweep"] for _, v in rows): sys.exit("plane sweep dropped records: add it to the legend")
b.legend([plt.Rectangle((0, 0), 1, 1, color=col) for _, col in F[:2]], ["kept", "dropped: scaffold stage (plane sweep dropped 0)"], fontsize=9,
         loc="upper center", bbox_to_anchor=(0.45, -0.1), ncol=2, frameon=False)
b.spines[["top", "right"]].set_visible(False); b.set_xlim(0, 125); b.set_xticks([0, 25, 50, 75, 100])
fig.tight_layout(); fig.savefig(outp + ".png", dpi=150); fig.savefig(outp + ".pdf")
print(f"wrote {outp}.png and {outp}.pdf")
