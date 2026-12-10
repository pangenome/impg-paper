#!/usr/bin/env python3
"""Figures for the syng cross-species analysis.
Usage: 08-figures.py RES_DIR OUT_DIR
fig-why.png/pdf: (a) fraction of S288C#0 syncmers whose exact string is in the homologous region, by syncmer length L (s = 8), observed and
uniform-substitution theory (1-d)^L; (b) walk runs (consecutive S288C syncmers that are also adjacent in the haplotype) by length, L = 63;
(c) fraction of impg walk seeds (W consecutive syncmers) that hit the haplotype, by W, L = 63.
fig-cost.png/pdf: S. paradoxus recall against impg on the FastGA PAF versus bp on other chromosomes and versus summed query time."""
import sys, glob, re, csv, collections, os
import matplotlib, matplotlib.ticker; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R, O = sys.argv[1:3]; os.makedirs(O, exist_ok=True)
rd = lambda f: list(csv.DictReader(open(f), delimiter="\t"))
COL = {"S.cerevisiae": "#4C72B0", "S.paradoxus": "#DD8452", "S.kudriavzevii": "#C44E52"}
SPN = {"S.cerevisiae": "S. cerevisiae", "S.paradoxus": "S. paradoxus", "S.kudriavzevii": "S. kudriavzevii"}
div = {r["haplotype"]: r for r in rd(f"{R}/01-divergence.haps.tsv")}
sh = {}
for f in glob.glob(f"{R}/02-shared.s*_L*_W*.haps.tsv"):
    s, L, W = map(int, re.search(r"s(\d+)_L(\d+)_W(\d+)", f).groups())
    for r in rd(f): sh[s, L, W, r["haplotype"]] = r
plt.rcParams.update({"font.size": 9})
fig, ax = plt.subplots(1, 3, figsize=(11, 3.4))
Ls = sorted({k[1] for k in sh if k[0] == 8 and k[2] == 5})
seen = set()
for h, d in div.items():
    sp = d["species"]; ys = [float(sh[8, L, 5, h]["shared_frac"]) for L in Ls]; ex = [float(sh[8, L, 5, h]["exp_shared_frac"]) for L in Ls]
    ax[0].plot(Ls, ys, "-o", color=COL[sp], ms=3, lw=1, label=SPN[sp] if sp not in seen else None); seen.add(sp)
    ax[0].plot(Ls, [max(e, 1e-7) for e in ex], ":", color=COL[sp], lw=0.8)
ax[0].plot([], [], ":", color="gray", label="theory (1-d)^L, uniform d")
ax[0].set_yscale("log"); ax[0].set_xlabel("syncmer length L (bp), s = 8"); ax[0].set_ylabel("S288C syncmers found in the\nhomologous region (fraction)")
ax[0].set_ylim(1e-6, 1.5); ax[0].invert_xaxis(); ax[0].legend(fontsize=7, loc="lower left"); ax[0].set_title("a  identical syncmers", loc="left", fontsize=9)
rl = collections.defaultdict(dict)
for r in rd(f"{R}/02-shared.s8_L63_W5.runlen.tsv"): rl[r["haplotype"]][int(r["run_length"])] = int(r["count"])
for h, d in div.items():
    c = rl[h]; xs = list(range(1, 31)); ys = [sum(v for k, v in c.items() if k >= x) for x in xs]
    ax[1].plot(xs, [max(y, 0.5) for y in ys], color=COL[d["species"]], lw=1)
ax[1].axvline(5, color="k", ls="--", lw=0.8); ax[1].text(5.4, 2e5, "impg seed:\n5 syncmers", fontsize=7)
ax[1].set_yscale("log"); ax[1].set_ylim(0.8, 1e6); ax[1].set_xlabel("walk run length n (syncmers), L = 63"); ax[1].set_ylabel("walk runs of length >= n\n(129 tiles)")
ax[1].set_title("b  consecutive shared syncmers", loc="left", fontsize=9)
Ws = sorted({k[2] for k in sh if k[0] == 8 and k[1] == 63})
for h, d in div.items():
    ys = [float(sh[8, 63, W, h]["seed_frac"]) for W in Ws]
    ax[2].plot(Ws, [max(y, 1e-6) for y in ys], "-o", color=COL[d["species"]], ms=3, lw=1)
ax[2].set_yscale("log"); ax[2].set_xticks(Ws); ax[2].set_xlabel("walk seed length W (syncmers), L = 63"); ax[2].set_ylabel("impg seeds that hit the\nhaplotype (fraction)")
ax[2].set_title("c  seeds of W syncmers", loc="left", fontsize=9)
fig.tight_layout(); [fig.savefig(f"{O}/fig-why.{e}", dpi=200) for e in ("png", "pdf")]
S = {}
for f in sorted(glob.glob(f"{R}/05-*.settings.tsv")):
    for r in rd(f): S[r["setting"]] = r
def parse(n):  # setting names: [s<S>_]L<L>[_default|_w<W>][_mca0][_gap10k|_gap200k][_x[_m4]]
    m = re.fullmatch(r"(?:s(\d+)_)?L(\d+)(?:_default)?(?:_w(\d))?(_mca0)?(?:_gap(\d+)k)?(_x(?:_m4)?)?", n)
    if not m: return None
    sm, L, W, mca0, gap, x = m.groups()
    return dict(s=int(sm or 8), L=int(L), W=int(W or 5), mca0=bool(mca0), gap=int(gap or 50), x=bool(x))
P = {n: parse(n) for n in S}; P = {n: p for n, p in P.items() if p}
LCOL = {63: "#000000", 47: "#4C72B0", 31: "#55A868", 23: "#DD8452", 15: "#C44E52", 11: "#8172B2", 9: "#937860"}
fig, ax = plt.subplots(1, 2, figsize=(10, 4.2))
for a, key, xl in ((ax[0], "other_chr_bp", "bp on other chromosomes, all haplotypes (Mb)"), (ax[1], "sum_query_s", "summed query time, 129 tiles (s)")):
    X = lambda r: float(r[key]) / (1e6 if key == "other_chr_bp" else 1)
    for L in sorted({p["L"] for p in P.values()}, reverse=True):
        main = sorted([(p["W"], n) for n, p in P.items() if p["L"] == L and p["s"] == 8 and not p["mca0"] and p["gap"] == 50 and not p["x"]], reverse=True)
        if not main: continue
        xs = [X(S[n]) for _, n in main]; ys = [float(S[n]["par_recall"]) for _, n in main]
        a.plot(xs, ys, "-o", color=LCOL[L], ms=4, lw=1, label=f"L = {L}")
        for (W, n), x, y in zip(main, xs, ys): a.annotate(f"W{W}", (x, y), fontsize=6, xytext=(3, -8), textcoords="offset points", color=LCOL[L])
        for n, p in P.items():
            if p["L"] != L or p["s"] != 8 or (p["gap"] == 50 and not p["x"] and not p["mca0"]): continue
            mk = "x" if p["x"] else ("v" if p["gap"] == 10 else ("^" if p["gap"] == 200 else "D"))
            a.scatter(X(S[n]), float(S[n]["par_recall"]), marker=mk, s=22, **({"color": LCOL[L]} if mk == "x" else {"facecolors": "none", "edgecolors": LCOL[L]}), lw=0.9)
    d = S["L63_default"]; a.scatter(X(d), float(d["par_recall"]), marker="*", s=120, color="k", zorder=4)
    a.set_xscale("log"); a.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}")); a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); a.set_xlabel(xl); a.set_ylabel("S. paradoxus recall\n(fraction of impg-on-FastGA bp)"); a.set_ylim(-0.03, 1.03); a.grid(alpha=0.3)
for mk, lab in (("*", "default (L 63, W 5, gap 50 kb)"), ("v", "chain gap 10 kb"), ("^", "chain gap 200 kb"), ("D", "no chain anchor filter"), ("x", "transitive -x")):
    ax[1].scatter([], [], marker=mk, color="gray", facecolors="none" if mk in "v^D" else "gray", label=lab)
ax[0].legend(fontsize=7, loc="center right", title="syncmer length (s = 8)", title_fontsize=7); ax[1].legend(fontsize=7, loc="lower right")
ax[0].set_title("a  recall against off-target bp", loc="left", fontsize=9); ax[1].set_title("b  recall against query time", loc="left", fontsize=9)
fig.tight_layout(); [fig.savefig(f"{O}/fig-cost.{e}", dpi=200) for e in ("png", "pdf")]
print("figures written to", O)
