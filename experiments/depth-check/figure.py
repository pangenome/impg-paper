#!/usr/bin/env python3
"""Share of the bases in each class of the text, per way of counting, all by extents, as impg counts: the draft in blue, the old numbers of the paper in orange, every other count in gray.
Usage: figure.py RESULTS_DIR OUT.png"""
import sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
D, out = sys.argv[1:3]
read = lambda f: [l.rstrip("\n").split("\t") for l in list(open(f"{D}/{f}"))[1:]]
bp = {"paper": [0] * 4, "nomerge": [0] * 4}
for v, s, n, b in read("numbers.tsv"):
    if v == "every" and s in bp: n = int(n); bp[s][0 if n == 47 else 1 if n > 23 else 2 if n > 4 else 3] += int(b)
for samples, a, how, place, _, *c, _ in read("extents.tsv"):
    if (samples, how, place) == ("47", "extents", "all"): bp[a] = list(map(int, c))
name = {"paper": "old numbers, impg depth --ref S288C", "nomerge": "the same with --merge-tolerance 0", "FastGA of the paper": "the draft, impg depth -b", "FastGA before the filter": "the same, FastGA without filter",
        "minimap2 sens": "minimap2 sens", "minimap2 all.sens": "minimap2 sens, all chains", "minimap2 asm20": "minimap2 asm20", "minimap2 all.asm20": "minimap2 asm20, all chains"}
rows = list(name); color = {"paper": "#d9772b", "FastGA of the paper": "#257de0"}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8})
fig, axes = plt.subplots(1, 4, figsize=(9.6, 0.27 * len(rows) + 1.0), sharey=True, gridspec_kw={"width_ratios": [1.3, 1.3, 1, 1], "wspace": 0.12})
for k, (ax, t) in enumerate(zip(axes, ("in all 47 samples", "in 24 to 46", "in 5 to 23", "in at most 4"))):
    x = [100 * bp[s][k] / sum(bp[s]) for s in rows]
    ax.barh(range(len(rows)), x, height=0.62, color=[color.get(s, "#b9bec4") for s in rows], linewidth=0)
    for i, v in enumerate(x): ax.text(v + 0.015 * max(x), i, f"{v:.1f}", va="center", color="#191919", fontsize=7.5)
    ax.set_xlim(0, max(x) * 1.2); ax.set_title(t, loc="left", fontsize=8.5, color="#191919"); ax.set_xticks([])
    for q in ("top", "right", "bottom"): ax.spines[q].set_visible(False)
    ax.spines["left"].set_color("#c2c2c2"); ax.tick_params(length=0, colors="#191919")
axes[0].set_yticks(range(len(rows)), [name[s] for s in rows]); axes[0].set_ylim(len(rows) - 0.5, -0.5)
fig.text(0.01, 0.985, "% of the bases of 48 yeast haplotypes with a homolog", va="top", fontsize=9, weight="bold", color="#191919")
fig.text(0.995, 0.985, "each panel has its own scale", va="top", ha="right", fontsize=7.5, color="#5f6368")
fig.subplots_adjust(left=0.235, right=0.995, bottom=0.03, top=0.8); fig.savefig(out, dpi=200)
print("bars", {s: [round(100 * z / sum(bp[s]), 2) for z in bp[s]] for s in rows})
