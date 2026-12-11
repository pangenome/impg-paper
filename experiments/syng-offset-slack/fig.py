#!/usr/bin/env python3
"""Figure syng-offset-slack.{png,pdf}, yeast11 (129 S288C#0 100 kb tiles) and human5 (40 CHM13 100 kb tiles).
a) gaps between consecutive syncmer starts (step, bp) over all indexed sequences; b) recall vs impg on FastGA PAF by --syng-seed-offset-slack;
c) gapped-seed ceiling among missed 5-syncmer seed x haplotype pairs; d) summed query time; e) index size (SYNG slack 0, impg on PAF, impg on TPA).
Usage: fig.py TABLE_DIR OUT_PREFIX"""
import sys, csv, collections
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
T, O = sys.argv[1:3]
rd = lambda f: list(csv.DictReader(open(f), delimiter="\t"))
SETS = {"yeast11": ("sp", "y", f"{T}/yeast11.sweep.tsv", f"{T}/yeast11.steps.hist.tsv", f"{T}/yeast11.gapped.tsv", ["cer", "par", "kud"]),
        "human5": ("h", "h", f"{T}/human.sweep.tsv", f"{T}/human5.steps.hist.tsv", f"{T}/human5.gapped.tsv", ["hg002", "hprc"])}
NAME = {"cer": "S. cerevisiae (5 hap.)", "par": "S. paradoxus (2)", "kud": "S. kudriavzevii (3)", "chm13": "CHM13 (other copies)", "hg002": "HG002 (2 hap.)", "hprc": "HG00097, HG01346"}
COL = {"cer": "#257de0", "par": "#f47230", "kud": "#00b894", "chm13": "#6c5ce7", "hg002": "#d63031", "hprc": "#e1a100"}
NS = [0, 1, 2, 4, 8]
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
fig, AX = plt.subplots(2, 3, figsize=(17, 9.5)); ax = AX.flatten()
a = ax[0]
for (s, (_, _, _, hf, _, _)), c in zip(SETS.items(), ("#257de0", "#d63031")):
    h = collections.Counter()
    for r in rd(hf): h[int(r["step_bp"])] += int(r["count"])
    n = sum(h.values()); gt = sum(v for k, v in h.items() if k > 55)
    xs = sorted(k for k in h if k <= 60)
    a.plot(xs, [h[k] / n for k in xs], "-", color=c, lw=1.6, label=f"{s}: {n:,} syncmers, max step {max(h):,} bp,\n{gt:,} steps > 55 bp (all across non-ACGT bases)")
a.axvline(55, color="#555555", lw=1, ls="--"); a.text(54, 0.02, "L - s = 55 bp", ha="right", fontsize=7.5, transform=a.get_xaxis_transform())
a.set_yscale("log"); a.set_xlim(0, 60); a.set_xlabel("step between consecutive syncmer starts (bp)"); a.set_ylabel("fraction of steps")
a.set_title("a  syncmer steps", loc="left"); a.legend(fontsize=7.5, frameon=False, loc="upper center")
a = ax[1]
for s, (p, _, sf, _, _, gr) in SETS.items():
    SW = {r["run"]: r for r in rd(sf) if r["class"] == "all"}
    for g in gr:
        a.plot(range(len(NS)), [float(SW[f"{p}_N{n}"][f"recall_{g}"]) for n in NS], "-o", color=COL[g], lw=2, ms=5, label=f"{s} {NAME[g]}")
a.set_xticks(range(len(NS))); a.set_xticklabels(NS); a.set_xlabel("--syng-seed-offset-slack (bp per step)")
a.set_ylabel("recall vs impg on FastGA PAF (same chromosome)"); a.set_ylim(0, 1.02); a.set_title("b  recall", loc="left"); a.legend(fontsize=6.5, frameon=False, loc="center right")
a = ax[2]; labs = []; i = 0
K = [("best_5", "5 of 5, spacing moved or extra syncmer", "#2d3436"), ("best_4", "4 of 5", "#0984e3"), ("best_3", "3 of 5", "#74b9ff"), ("best_le2", "2 or fewer", "#dfe6e9"), ("capped", "node > 20,000 copies", "#fab1a0")]
for s, (_, _, _, _, gf, _) in SETS.items():
    for r in rd(gf):
        if r["class"] != "all": continue
        m = int(r["missed_pairs"]); b = 0
        for k, lab, c in K:
            v = int(r[k]) / m; a.bar(i, v, bottom=b, color=c, label=lab if i == 0 else None); b += v
        labs.append(f"{s}\n{r['group']}\n{m:,}"); i += 1
a.set_xticks(range(i)); a.set_xticklabels(labs, fontsize=7); a.set_ylabel("fraction of missed seed x haplotype pairs"); a.set_ylim(0, 1.0); a.set_xlabel("set, group, missed pairs")
a.set_title("c  gapped-seed ceiling (+-8 bp)", loc="left"); a.legend(fontsize=7, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.3), ncol=3)
for a, col, yl, tt, f in ((ax[3], "sum_query_s", "summed query time (s)", "d  query time", 1), (ax[4], "index_bytes", "index size (MB)", "e  index size", 1e-6)):
    for j, (s, (p, al, sf, _, _, _)) in enumerate(SETS.items()):
        SW = {r["run"]: r for r in rd(sf) if r["class"] == "all"}
        for k, (run, lab, c) in enumerate(((f"{p}_N0", "SYNG", "#257de0"), (f"{al}_paf", "impg on PAF", "#636e72"), (f"{al}_tpa", "impg on TPA", "#00b894"))):
            v = float(SW[run][col]) * f; a.bar(j * 4 + k, v, color=c, label=lab if j == 0 else None); a.text(j * 4 + k, v, f"{v:,.1f}", ha="center", va="bottom", fontsize=6.5)
    a.set_xticks([1, 5]); a.set_xticklabels([f"{s}\n{SW_t}" for s, SW_t in (("yeast11", "129 tiles"), ("human5", "40 tiles"))]); a.set_yscale("log"); a.set_ylim(top=a.get_ylim()[1] * 4); a.set_ylabel(yl); a.set_title(tt, loc="left"); a.legend(fontsize=7.5, frameon=False, loc="upper left")
a = ax[5]; CLS = ["unique", "vntr", "sd", "alpha", "hsat"]; HS = {(r["run"], r["class"]): r for r in rd(f"{T}/human.sweep.tsv")}
for k, (run, lab, c) in enumerate((("h_N0", "SYNG (same at every slack)", "#257de0"), ("h_paf", "impg on PAF (= TPA)", "#636e72"))):
    for key, hatch, lab2 in (("outside_truth_Mb", None, "same chromosome outside truth"), ("other_chr_Mb", "//", "other chromosomes")):
        v = [float(HS[run, cl][key]) for cl in CLS]; xs = [i * 5 + k * 2 + (key == "other_chr_Mb") for i in range(len(CLS))]
        a.bar(xs, v, color=c, hatch=hatch, edgecolor="white", label=f"{lab}, {lab2}")
        for x, y in zip(xs, v):
            if y > 0: a.text(x, y, f"{y:.2f}" if y < 10 else f"{y:.0f}", ha="center", va="bottom", fontsize=6.5)
a.set_xticks([i * 5 + 1.5 for i in range(len(CLS))]); a.set_xticklabels([f"{c}\n8 tiles" for c in CLS]); a.set_yscale("symlog", linthresh=0.01); a.set_ylim(0, 1e6)
a.set_ylabel("Mb"); a.set_title("f  human5 noise by CHM13 region class", loc="left"); a.legend(fontsize=7, frameon=False, loc="upper left")
fig.suptitle("impg syng query with --syng-seed-offset-slack: walk seeds of 5 syncmers, --syng-max-chain-gap 30000, -d 0, truth = impg on FastGA PAF", fontsize=10)
fig.tight_layout(h_pad=3)
for ext in ("png", "pdf"): fig.savefig(f"{O}.{ext}", dpi=150)
