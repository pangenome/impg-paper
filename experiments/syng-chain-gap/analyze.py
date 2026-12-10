#!/usr/bin/env python3
"""Tables and figure for the --syng-max-chain-gap sweep.
Usage: analyze.py W FIGDIR [SET]   (W = work dir with out/, data/, regions.tsv; writes W/tables/*.tsv and FIGDIR/syng-chain-gap.{png,pdf};
SET=yeast11-cer: alleles only on the 6 S. cerevisiae haplotypes, outputs *.cer.tsv and syng-chain-gap.cer.{png,pdf})
Tiles: 129 S288C#0 100 kb tiles, -d 0. 'self' = the query interval itself; it is subtracted from every method before bp, precision and recall.
Precision/recall in bp vs FastGA or wfmash PAF projections (same impg), per tile on the union of intervals per target contig, strand ignored, summed over tiles.
'same' = target chromosome equals the query chromosome (trailing _N contig suffix dropped), any haplotype; 'other' = other chromosomes.
Alleles: per region and haplotype, the expected span (Fig. 2: FastGA -d 10000 rows on the query chromosome, largest contig; SV: wfmash CIGAR projection);
syng rows (-d 0) overlapping it are counted; split = more than one row. Gene copies (identity >= 0.80) inside the span are checked against the rows."""
import sys, os, re, collections, glob
W, FIG = sys.argv[1], sys.argv[2]
SET = sys.argv[3] if len(sys.argv) > 3 else "yeast11"
SFX = {"yeast11": "", "yeast11-cer": ".cer"}[SET]
T = f"{W}/tables"; os.makedirs(T, exist_ok=True)
GAPS = [1, 500, 1000, 2000, 3000, 5000, 7500, 10000, 15000, 20000, 30000, 50000, 100000]
MODES = ["default", "raw"]
CER = {"S288C#0", "ABA#0", "AIC#0", "AIS#1", "AIS#2", "CIH#1"}
HAPS = ["S288C#0", "ABA#0", "AIC#0", "AIS#1", "AIS#2", "CIH#1", "CBS432#0", "YPS138#0", "CR85#0", "IFO1802#0", "ZP591#0"]
if SET == "yeast11-cer": HAPS = [h for h in HAPS if h in CER]
chrom = lambda s: re.sub(r"_\d+$", "", s.split("#")[2])
hap = lambda s: "#".join(s.split("#")[:2])
def log(*a): print(*a, file=sys.stderr, flush=True)
def parse_r(r): c, x = r.rsplit(":", 1); a, b = x.split("-"); return c, int(a), int(b)
def read_bed(f):
    out = []
    for l in open(f):
        x = l.split("\t"); out.append((x[0], int(x[1]), int(x[2])))
    return out
def union(iv):  # list of (s, e) -> merged
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]: out[-1][1] = max(out[-1][1], e)
        else: out.append([s, e])
    return out
def subtract(iv, a, b):
    out = []
    for s, e in iv:
        if e <= a or s >= b: out.append([s, e]); continue
        if s < a: out.append([s, a])
        if e > b: out.append([b, e])
    return out
def inter(x, y):
    i = j = t = 0
    while i < len(x) and j < len(y):
        t += max(0, min(x[i][1], y[j][1]) - max(x[i][0], y[j][0]))
        if x[i][1] < y[j][1]: i += 1
        else: j += 1
    return t
L = lambda iv: sum(e - s for s, e in iv)

tiles = [(i, l.split("\t")) for i, l in enumerate(open(f"{W}/data/windows.tsv").read().splitlines()) if l.split("\t")[4] == "tile"]
assert len(tiles) == 129, len(tiles)
def method_dirs():
    yield "fastga", "paf", f"{W}/out/paf/fastga/tiles"
    yield "wfmash", "paf", f"{W}/out/paf/wfmash/tiles"
    for m in MODES:
        for g in GAPS: yield f"syng_{m}_{g}", m, f"{W}/out/syng/{m}/gap{g}/tiles"
# per tile: {contig: union intervals without self}, plus row stats
def load(d):
    per, rows = [], collections.Counter()
    for i, w in tiles:
        qc, qs, qe = w[1], int(w[2]), int(w[3])
        f = f"{d}/{i}.bed"
        if not os.path.exists(f): sys.exit(f"missing {f}")
        by = collections.defaultdict(list)
        for c, s, e in read_bed(f):
            sp = "cer" if hap(c) in CER else "noncer"
            selfrow = c == qc and s < qe and e > qs
            cat = "self" if selfrow else ("same" if chrom(c) == chrom(qc) else "other")
            rows["rows"] += 1; rows[f"rows_{cat}"] += 1
            if cat != "self":
                rows[f"bp_{cat}"] += e - s; rows[f"bp_{sp}_{cat}"] += e - s
                if e - s >= 20000: rows[f"rows20k_{cat}"] += 1; rows[f"bp20k_{cat}"] += e - s
            by[c].append((s, e))
        per.append({c: (subtract(union(v), qs, qe) if c == qc else union(v)) for c, v in by.items()})
    return per, rows
def cat_of(c, qc): return "same" if chrom(c) == chrom(qc) else "other"

data = {}
for name, mode, d in method_dirs():
    data[name] = load(d); log(f"loaded {name}: {data[name][1]['rows']} rows")
# timing
tim = {}
sw = {tuple(l.split("\t")[:2]): float(l.split("\t")[2]) for l in open(f"{W}/out/syng/setting_wall.tsv")}
for m in MODES:
    for g in GAPS:
        st = [l.rstrip("\n").split("\t") for l in open(f"{W}/out/syng/{m}/gap{g}/stats.tsv")]
        bad = [s for s in st if s[1] != "0"]
        if bad: sys.exit(f"failed queries in {m} gap {g}: {bad[:3]}")
        tl = [s for s in st if s[0].startswith("tiles:")]
        assert len(tl) == 129, (m, g, len(tl))
        tim[f"syng_{m}_{g}"] = (sum(float(s[2]) for s in tl), max(float(s[2]) for s in tl), max(int(s[5]) for s in tl) / 1024, sw[(m, str(g))])

with open(f"{T}/tiles{SFX}.tsv", "w") as o:
    o.write("method\tmode\tgap\trows\tself_rows\tsame_rows\tother_rows\tsame_Mb\tother_Mb\tnoncer_same_Mb\tnoncer_other_Mb\tother_rows_ge20kb\tother_Mb_ge20kb\tall_nonself_Mb_ge20kb\t"
            "tile_wall_sum_s\ttile_wall_max_s\tpeak_rss_MB\tsetting_wall_s\n")
    for name, mode, _ in method_dirs():
        r = data[name][1]; g = name.split("_")[-1] if name.startswith("syng") else "NA"
        t = tim.get(name, ("NA",) * 4)
        o.write("\t".join(map(str, [name, mode, g, r["rows"], r["rows_self"], r["rows_same"], r["rows_other"], f"{r['bp_same']/1e6:.3f}", f"{r['bp_other']/1e6:.3f}",
            f"{r['bp_noncer_same']/1e6:.3f}", f"{r['bp_noncer_other']/1e6:.3f}", r["rows20k_other"], f"{r['bp20k_other']/1e6:.3f}",
            f"{(r['bp20k_other']+r['bp20k_same'])/1e6:.3f}"] + [f"{x:.1f}" if isinstance(x, float) else x for x in t])) + "\n")

# precision / recall
pr = {}
with open(f"{T}/precision_recall{SFX}.tsv", "w") as o:
    o.write("method\tmode\tgap\ttruth\tclass\tmethod_Mb\ttruth_Mb\tshared_Mb\tprecision\trecall\n")
    for name, mode, _ in method_dirs():
        for truth in ("fastga", "wfmash"):
            if name == truth: continue
            acc = collections.Counter()
            for k, (i, w) in enumerate(tiles):
                qc = w[1]; A, B = data[name][0][k], data[truth][0][k]
                for c in set(A) | set(B):
                    for cl in (cat_of(c, qc), "all") + ((("noncer_" + cat_of(c, qc)),) if hap(c) not in CER else ()):
                        a, b = A.get(c, []), B.get(c, [])
                        acc[cl, "m"] += L(a); acc[cl, "t"] += L(b); acc[cl, "x"] += inter(a, b)
            for cl in ("all", "same", "other", "noncer_same", "noncer_other"):
                p = acc[cl, "x"] / acc[cl, "m"] if acc[cl, "m"] else float("nan"); rc = acc[cl, "x"] / acc[cl, "t"] if acc[cl, "t"] else float("nan")
                pr[name, truth, cl] = (p, rc)
                g = name.split("_")[-1] if name.startswith("syng") else "NA"
                o.write(f"{name}\t{mode}\t{g}\t{truth}\t{cl}\t{acc[cl,'m']/1e6:.3f}\t{acc[cl,'t']/1e6:.3f}\t{acc[cl,'x']/1e6:.3f}\t{p:.4f}\t{rc:.4f}\n")

# alleles
regs = [l.rstrip("\n").split("\t") for l in open(f"{W}/regions.tsv")][1:] + [l.rstrip("\n").split("\t") for l in open(f"{W}/regions_large.tsv")][1:]
KINDS = ["fig2", "sv", "sv_large"]
modes_of = lambda kind: ["default"] if kind == "sv_large" else MODES  # --syng-raw ignores the gap, so the large SVs ran in default mode only
COPYGENES = {"CUP1": ["CUP1-1"], "ENA": ["ENA1"], "ASP3": ["ASP3-1"], "MAL1": ["MAL11", "MAL12", "MAL13"]}
copies = [l.rstrip("\n").split("\t") for l in open(f"{W}/scripts/copies.yeast11.tsv")][1:]
expected = []  # (region, hap, contig, s, e, genes in span as (s,e))
for name, q, kind, oh, ex, si, oi in regs:
    qc, qs, qe = parse_r(q)
    if kind in ("sv", "sv_large"):
        if oh not in HAPS: log(f"allele {name} {oh}: haplotype not in {SET}, skipped"); continue
        c, s, e = parse_r(ex); expected.append((name, oh, c, s, e, kind, []))
        continue
    rows = read_bed(f"{W}/out/paf/fastga/regions/{name}.d10000.bed")
    for h in HAPS:
        hr = [(c, s, e) for c, s, e in rows if hap(c) == h and chrom(c) == chrom(qc)]
        if not hr: log(f"allele {name} {h}: no FastGA -d 10000 row on {chrom(qc)}, skipped"); continue
        bp = collections.Counter()
        for c, s, e in hr: bp[c] += e - s
        c = bp.most_common(1)[0][0]
        s, e = min(x[1] for x in hr if x[0] == c), max(x[2] for x in hr if x[0] == c)
        gs = [(int(x[4]) - int(x[1]), int(x[4])) for x in copies if x[0] in COPYGENES[name] and x[2] == c and float(x[6]) >= 0.80 and int(x[4]) - int(x[1]) >= s and int(x[4]) <= e]
        expected.append((name, h, c, s, e, kind, gs))
def allele_stats(bed, c, s, e, gs):
    rr = sorted((r for r in read_bed(bed) if r[0] == c and r[1] < e and r[2] > s), key=lambda r: r[1])
    if not rr: return 0, 0.0, 0.0, 0
    big = max(rr, key=lambda r: min(r[2], e) - max(r[1], s))
    cov_big = (min(big[2], e) - max(big[1], s)) / (e - s)
    cov_all = L([[max(a, s), min(b, e)] for a, b in union([(r[1], r[2]) for r in rr])]) / (e - s)
    g_in = sum(1 for a, b in gs if big[1] <= a and b <= big[2])
    return len(rr), cov_big, cov_all, g_in
al = {}
with open(f"{T}/alleles{SFX}.tsv", "w") as o:
    o.write("region\tkind\thaplotype\texpected\texpected_bp\tcopies_ge0.80\tmethod\tmode\tgap\trows\tlargest_row_cov\tall_rows_cov\tcopies_in_largest_row\n")
    for (name, h, c, s, e, kind, gs) in expected:
        meths = [("fastga_d0", "paf", "NA", f"{W}/out/paf/fastga/regions/{name}.d0.bed"), ("wfmash_d0", "paf", "NA", f"{W}/out/paf/wfmash/regions/{name}.d0.bed")]
        meths += [(f"syng_{m}_{g}", m, g, f"{W}/out/syng/{m}/gap{g}/regions/{name}.bed") for m in modes_of(kind) for g in GAPS]
        for mn, m, g, f in meths:
            n, cb, ca, gi = allele_stats(f, c, s, e, gs); al[name, h, mn] = (n, cb, ca, gi)
            o.write(f"{name}\t{kind}\t{h}\t{c}:{s}-{e}\t{e-s}\t{len(gs)}\t{mn}\t{m}\t{g}\t{n}\t{cb:.3f}\t{ca:.3f}\t{gi}\n")
# first split: largest gap, scanning down from 100000, where rows exceed rows at 100000
with open(f"{T}/allele_first_split{SFX}.tsv", "w") as o:
    o.write("region\tkind\thaplotype\tmode\trows_by_gap(" + ",".join(map(str, GAPS)) + ")\tlargest_row_cov_by_gap\trows_at_100000\tfirst_split_gap\n")
    for (name, h, c, s, e, kind, gs) in expected:
        for m in modes_of(kind):
            ns = [al[name, h, f"syng_{m}_{g}"][0] for g in GAPS]; cbs = [al[name, h, f"syng_{m}_{g}"][1] for g in GAPS]
            fs = next((g for g, n in zip(reversed(GAPS), reversed(ns)) if n > ns[-1]), "none")
            o.write(f"{name}\t{kind}\t{h}\t{m}\t{','.join(map(str, ns))}\t{','.join(f'{x:.2f}' for x in cbs)}\t{ns[-1]}\t{fs}\n")
nk = {k: sum(1 for x in expected if x[5] == k) for k in KINDS}
split, missing = {}, {}
for k in KINDS:
    for m in modes_of(k):
        for g in GAPS:
            ex = [x for x in expected if x[5] == k]
            split[k, m, g] = sum(1 for x in ex if al[x[0], x[1], f"syng_{m}_{g}"][0] > 1)
            missing[k, m, g] = sum(1 for x in ex if al[x[0], x[1], f"syng_{m}_{g}"][0] == 0)
with open(f"{T}/allele_counts{SFX}.tsv", "w") as o:
    o.write("set\tmode\tgap\talleles\tsplit(rows>1)\tmissing(rows=0)\tone_row\n")
    for k in KINDS:
        for m in modes_of(k):
            for g in GAPS: o.write(f"{k}\t{m}\t{g}\t{nk[k]}\t{split[k,m,g]}\t{missing[k,m,g]}\t{nk[k]-split[k,m,g]-missing[k,m,g]}\n")
log(f"alleles: {nk}")

# figure
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
C = {"default": "#257de0", "raw": "#f47230", "fastga": "#00b894", "wfmash": "#f2a600"}
LS = {"fastga": "--", "wfmash": ":"}
fig, ax = plt.subplots(1, 3, figsize=(15, 4.8))
xs = list(range(len(GAPS))); xl = [f"{g/1000:g}k" if g >= 1000 else str(g) for g in GAPS]; x50 = GAPS.index(50000)
a = ax[0]
a.plot(xs, [data[f"syng_default_{g}"][1]["bp_other"] / 1e6 for g in GAPS], "-o", color=C["default"], lw=2, ms=5, label="syng, all rows")
a.plot(xs, [data[f"syng_default_{g}"][1]["bp20k_other"] / 1e6 for g in GAPS], "--o", color=C["default"], lw=1.5, ms=4, mfc="white", label="syng, rows >= 20 kb")
a.axhline(data["syng_raw_50000"][1]["bp_other"] / 1e6, color=C["raw"], lw=1.5, label="syng --syng-raw (same at every gap)")
for t in ("fastga", "wfmash"): a.axhline(data[t][1]["bp_other"] / 1e6, color=C[t], ls=LS[t], lw=1.5, label=f"{t} PAF")
a.set_ylabel("Mb on other chromosomes, 129 tiles"); a.set_title("Output on other chromosomes")
a = ax[1]
for t in ("fastga", "wfmash"):
    a.plot(xs, [pr[f"syng_default_{g}", t, "same"][1] for g in GAPS], "-", marker="o" if t == "fastga" else "s", color=C[t], lw=2, ms=5, label=f"recall vs {t}")
    a.plot(xs, [pr[f"syng_default_{g}", t, "same"][0] for g in GAPS], "--", marker="o" if t == "fastga" else "s", mfc="white", color=C[t], lw=1.5, ms=4, label=f"precision vs {t}")
    a.axhline(pr["syng_raw_50000", t, "same"][1], color=C[t], ls=":", lw=1.2, label=f"--syng-raw recall vs {t}")
a.set_ylabel("fraction of bp"); a.set_title("Same chromosome: recall and precision"); a.set_ylim(0, 1.02)
a = ax[2]
KC = {"fig2": "#257de0", "sv": "#00b894", "sv_large": "#ee7fac"}
KL = {"fig2": f"Fig. 2 regions x haplotypes ({nk['fig2']})", "sv": f"S288C indels 6.5-12.8 kb ({nk['sv']})", "sv_large": f"indels 15.5-45 kb ({nk['sv_large']}, 3 in rDNA)"}
for k in KINDS:
    a.plot(xs, [split[k, "default", g] for g in GAPS], "-o", color=KC[k], lw=2, ms=5, label=KL[k])
a.set_ylabel("alleles split into more than one row"); a.set_title(f"Allele splits (raw: Fig. 2 {split['fig2', 'raw', 1]}, S288C indels {split['sv', 'raw', 1]}, every gap)")
for a in ax:
    a.set_xticks(xs); a.set_xticklabels(xl, fontsize=8); a.set_xlabel("--syng-max-chain-gap (bp)"); a.grid(alpha=0.25, lw=0.6)
    a.axvline(x50, color="#888888", lw=0.8); a.spines[["top", "right"]].set_visible(False); a.legend(fontsize=7.5, frameon=False)
fig.suptitle(f"{SET}, impg {os.environ.get('IMPG_COMMIT', '')[:7]} syng query, default mode unless stated, -d 0; grey line: current default 50000", fontsize=10)
fig.tight_layout()
for ext in ("png", "pdf"): fig.savefig(f"{FIG}/syng-chain-gap{SFX}.{ext}", dpi=150)
log("figure written")
