#!/usr/bin/env python3
"""Figure of the check: (a) share of the pairs of sequences of the windows whose value differs by more than x from ksw2 on the two sequences
alone, (b-d) identity between the haplotypes in the CUP1 region as impg prints it, with every gap run counted once, and from ksw2.
Usage: 16-figure.py TABLES SPECIES OUT.png"""
import collections, csv, sys, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, numpy as np
from matplotlib.colors import LinearSegmentedColormap
T, SP, OUT = sys.argv[1:4]; INK, GREY = "#191919", "#666666"; R = "CUP1"; W, H = 7.2, 2.15
rows = lambda n: list(csv.DictReader(open(f"{T}/{n}"), delimiter="\t")); at = lambda x, y, w, h: [x / W, y / H, w / W, h / H]
plt.rcParams.update({"font.size": 7, "font.family": "sans-serif", "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .5, "xtick.major.width": .5, "ytick.major.width": .5, "xtick.minor.width": .3,
                     "axes.edgecolor": GREY, "text.color": INK, "axes.labelcolor": INK, "xtick.color": GREY, "ytick.color": GREY})
fig = plt.figure(figsize=(W, H)); ax = fig.add_axes(at(.5, .5, 2.0, 1.25)); C = collections.defaultdict(list); nw = sum(r["region"][0] == "w" for r in rows("b.regions.tsv"))
for r in rows("b.curves.tsv"):
    if r["class"] == "all": C[r["difference"]].append((float(r["threshold"]), 100 * float(r["share"]))); n = int(r["pairs"])
for k, c, l in (("identity_as_printed", "#257de0", "identity as printed"), ("identity_gap_runs_once", "#f47230", "identity, each gap run once"), ("jaccard_run20", "#00b894", "Jaccard, exact runs of 20 bp or more")): ax.plot(*zip(*C[k]), color=c, lw=1.5, label=l)
ax.set_xscale("log"); ax.set_xlim(1e-5, 1); ax.set_ylim(0, 100); ax.set_xlabel("difference from ksw2 on the two sequences alone"); ax.set_ylabel("pairs above it (%)"); ax.grid(axis="y", lw=.3, color="#dddddd"); ax.set_axisbelow(True)
ax.legend(frameon=False, fontsize=6, loc="upper right", bbox_to_anchor=(1.06, 1.06), handlelength=1.2, labelspacing=.3)
fig.text(.1 / W, 1.95 / H, f"a  {n:,} pairs, {nw:,} windows", weight="bold")
species = dict(l.rstrip("\n").split("\t") for l in open(SP)); M = {(r["a"], r["b"]): r for r in rows("b.panel-d.tsv") if r["region"] == R}; H48 = [h for h in species if any(h in k for k in M)]
cmap = LinearSegmentedColormap.from_list("blue", ["#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"]); lo = min(float(r[k]) for r in M.values() for k in ("identity", "identity_gap_runs_once", "ksw2_gapcomp"))
for i, (k, t) in enumerate((("identity", "b  as printed"), ("identity_gap_runs_once", "c  each gap run once"), ("ksw2_gapcomp", "d  ksw2"))):
    x0 = 2.85 + 1.33 * i; a = fig.add_axes(at(x0, .5, 1.25, 1.25)); m = [[1.0 if x == y else float(M[min(x, y), max(x, y)][k]) for y in H48] for x in H48]
    im = a.imshow(m, cmap=cmap, vmin=lo, vmax=1, interpolation="nearest"); a.set_xticks([]); a.set_yticks([]); a.set_xlabel(f"median {np.median([m[x][y] for x in range(len(H48)) for y in range(x)]):.4f}", labelpad=3)
    fig.text(x0 / W, 1.95 / H, t, weight="bold")
    for s in a.spines.values(): s.set_visible(False)
cb = fig.colorbar(im, cax=fig.add_axes(at(6.83, .5, .06, 1.25)), ticks=[lo, .8, .9, 1]); cb.ax.set_yticklabels([f"{lo:.2f}", "0.80", "0.90", "1.00"], fontsize=6); cb.outline.set_visible(False)
fig.text(2.85 / W, .1 / H, f"identity between the {len(H48)} haplotypes in the {R} region of S288C, order of the species table", color=GREY, fontsize=6.5)
fig.savefig(OUT, dpi=200)
