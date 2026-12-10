#!/usr/bin/env python3
"""Figure of S288C#0 alignments to S. kudriavzevii (CR85#0, IFO1802#0, ZP591#0) and S. paradoxus CBS432#0, per aligner setting, sweepga filter off and on.
Usage: 06-figure.py STATS_TSV OUT_PREFIX   (STATS_TSV from 03-stats.py) -> OUT_PREFIX.png, OUT_PREFIX.pdf
Panels: (a) S288C#0 fraction aligned on the same chromosome, (b) gap-compressed identity of same-chromosome records, (c) synteny (query bp on the
same chromosome / all aligned query bp), (d) aligner wall time summed over the 4 targets, with the largest peak RSS of the 4 runs.
S. kudriavzevii values are means of the 3 haplotypes."""
import sys, csv, collections
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
f, out = sys.argv[1:3]
R = list(csv.DictReader(open(f), delimiter="\t"))
order = list(dict.fromkeys(r["setting"] for r in R))
KUD = ("CR85#0", "IFO1802#0", "ZP591#0")
V = collections.defaultdict(dict)
for r in R: V[r["setting"], r["state"]][r["haplotype"]] = r
def mean(s, st, k):
    """mean over the 3 S. kudriavzevii haplotypes; identity and synteny only over haplotypes with same-chromosome records (None if none)"""
    hs = KUD if k == "frac_same" else [h for h in KUD if float(V[s, st][h]["frac_same"]) > 0]
    return sum(float(V[s, st][h][k]) for h in hs) / len(hs) if hs else None
COL = {"wfmash": "#4C72B0", "fastga": "#55A868", "minimap2": "#8172B2"}
tool = {r["setting"]: r["tool"] for r in R}
plt.rcParams.update({"font.size": 8})
fig, ax = plt.subplots(1, 4, figsize=(12, 6.5), sharey=True, gridspec_kw={"width_ratios": [1.3, 1, 1, 1]})
y = list(range(len(order)))[::-1]
for i, s in enumerate(order):
    yy = y[i]
    for st, mk in (("raw", "o"), ("filt", "s")):
        face = "white" if st == "raw" else None
        for j, (k, lo) in enumerate((("frac_same", None), ("gc_id", None), ("syn_frac", None))):
            m = mean(s, st, k)
            if m is not None: ax[j].scatter(m, yy + (0.15 if st == "raw" else -0.15), marker=mk, s=22, edgecolors=COL[tool[s]],
                          facecolors=face if face else COL[tool[s]], zorder=3)
            ax[j].scatter(float(V[s, st]["CBS432#0"][k]), yy + (0.15 if st == "raw" else -0.15), marker=mk, s=16, edgecolors="#999999",
                          facecolors="white" if st == "raw" else "#999999", zorder=2)
    wall = sum(float(V[s, "raw"][h]["wall_s"]) for h in KUD + ("CBS432#0",)); rss = max(int(V[s, "raw"][h]["max_rss_kb"]) for h in KUD + ("CBS432#0",))
    ax[3].barh(yy, wall, color=COL[tool[s]], height=0.6); ax[3].text(wall * 1.15, yy, f"{rss / 1048576:.1f} GB", va="center", fontsize=7)
ax[0].set_yticks(y); ax[0].set_yticklabels(order)
ax[0].set_xlabel("S288C#0 fraction aligned\non the same chromosome"); ax[0].set_title("a  aligned fraction", loc="left")
ax[1].set_xlabel("gap-compressed identity,\nsame-chromosome records"); ax[1].set_title("b  identity", loc="left")
ax[2].set_xlabel("aligned bp on the same chromosome /\nall aligned bp"); ax[2].set_title("c  synteny", loc="left")
ax[1].set_xlim(0.7, 0.9); ax[2].set_xlim(0.5, 1.01)
ax[3].set_xscale("log"); ax[3].set_xlabel("wall time, sum of 4 targets (s)\nlabel: peak RSS of one run\n12 threads (48: p70 s1000, s2000)"); ax[3].set_title("d  cost", loc="left")
ax[3].set_xlim(1, ax[3].get_xlim()[1] * 8)
for a in ax[:3]: a.grid(axis="x", lw=0.3)
h = [plt.Line2D([], [], marker="s", ls="", color=COL["wfmash"], label="S. kudriavzevii (mean of 3), sweepga filter on"),
     plt.Line2D([], [], marker="o", ls="", mfc="white", color=COL["wfmash"], label="S. kudriavzevii, filter off"),
     plt.Line2D([], [], marker="s", ls="", color="#999999", label="S. paradoxus CBS432#0, filter on"),
     plt.Line2D([], [], marker="o", ls="", mfc="white", color="#999999", label="CBS432#0, filter off")]
h += [plt.Line2D([], [], marker="s", ls="", color=c, label=t) for t, c in COL.items()]
fig.legend(handles=h, loc="lower center", ncol=4, fontsize=7, frameon=False)
fig.tight_layout(rect=(0, 0.07, 1, 1))
fig.savefig(out + ".png", dpi=200); fig.savefig(out + ".pdf")
print(f"wrote {out}.png/.pdf: {len(order)} settings")
