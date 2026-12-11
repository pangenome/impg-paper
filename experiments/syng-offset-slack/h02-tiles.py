#!/usr/bin/env python3
"""Pick CHM13 100 kb tiles (100 kb grid on chr1, chr9, chr19, chrX) in five classes from CHM13 annotations (T2T: censat v2.1, SD, RepeatMasker 4.1.2p1):
unique (no censat, no SD, < 1% RepeatMasker Simple_repeat/Low_complexity/Satellite), sd (>= 90% SD, no censat), vntr (no censat, < 10% SD, the 8 tiles
with the most RepeatMasker Simple_repeat bp, each >= 5%), alpha (>= 90% alpha satellite: censat hor, dhor, mon), hsat (>= 90% HSat2 or HSat3).
8 tiles per class, 2 per chromosome where possible, random.seed(42). Usage: h02-tiles.py FAI CENSAT SD RM OUT_WINDOWS OUT_ANNOT"""
import sys, random, collections
fai, censat, sd, rm, out, outa = sys.argv[1:7]; T = 100_000; P = "CHM13#0#"; CHRS = ["chr1", "chr9", "chr19", "chrX"]
LEN = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(fai)}
cov = collections.defaultdict(lambda: collections.defaultdict(list))
def add(key, c, s, e): cov[key][c].append((s, e))
for l in open(censat):
    f = l.split("\t"); n = f[3].split("_")[0]
    if f[0] not in CHRS: continue
    add("censat", f[0], int(f[1]), int(f[2]))
    if n in ("hor", "dhor", "mon"): add("alpha", f[0], int(f[1]), int(f[2]))
    if n in ("hsat2", "hsat3"): add("hsat", f[0], int(f[1]), int(f[2]))
for l in open(sd):
    f = l.split("\t")
    if f[0] in CHRS: add("sd", f[0], int(f[1]), int(f[2]))
for l in open(rm):
    f = l.split("\t")
    if f[0] in CHRS and f[6] in ("Simple_repeat", "Low_complexity", "Satellite"):
        add("lowc", f[0], int(f[1]), int(f[2]))
        if f[6] == "Simple_repeat": add("simple", f[0], int(f[1]), int(f[2]))
def tile_cov(key, c):
    """bp covered per tile index, after merging the intervals."""
    iv = sorted(cov[key][c]); m = []
    for s, e in iv:
        if m and s <= m[-1][1]: m[-1][1] = max(m[-1][1], e)
        else: m.append([s, e])
    out = collections.Counter()
    for s, e in m:
        for t in range(s // T, (e - 1) // T + 1): out[t] += min(e, (t + 1) * T) - max(s, t * T)
    return out
rows = []
for c in CHRS:
    n = LEN[P + c] // T; C = {k: tile_cov(k, c) for k in ("censat", "alpha", "hsat", "sd", "lowc", "simple")}
    for t in range(n): rows.append((c, t * T, (t + 1) * T, {k: C[k][t] / T for k in C}))
CLS = {"unique": lambda f: f["censat"] == 0 and f["sd"] == 0 and f["lowc"] < 0.01, "sd": lambda f: f["sd"] >= 0.9 and f["censat"] == 0,
       "vntr": lambda f: f["censat"] == 0 and f["sd"] < 0.1 and f["simple"] >= 0.05, "alpha": lambda f: f["alpha"] >= 0.9, "hsat": lambda f: f["hsat"] >= 0.9}
random.seed(42); pick = []
for cl, ok in CLS.items():
    cand = [r for r in rows if ok(r[3])]
    if cl == "vntr": cand = sorted(cand, key=lambda r: -r[3]["simple"])[:8]
    by = collections.defaultdict(list)
    for r in cand: by[r[0]].append(r)
    chosen = []
    for c in CHRS: chosen += random.sample(by[c], min(2, len(by[c])))
    rest = [r for r in cand if r not in chosen]; chosen += random.sample(rest, min(8 - len(chosen), len(rest)))
    print(f"{cl}: {len(cand)} candidate tiles, picked {len(chosen)} ({collections.Counter(r[0] for r in chosen)})", file=sys.stderr)
    pick += [(cl, r) for r in sorted(chosen[:8], key=lambda r: (CHRS.index(r[0]), r[1]))]
with open(out, "w") as o, open(outa, "w") as a:
    a.write("region\tclass\t" + "\t".join(f"frac_{k}" for k in ("censat", "alpha", "hsat", "sd", "lowc", "simple")) + "\n")
    for cl, (c, s, e, f) in pick:
        r = f"{P}{c}:{s}-{e}"; o.write(f"{r}\t{P}{c}\t{s}\t{e}\ttile\t{cl}\n")
        a.write(f"{r}\t{cl}\t" + "\t".join(f"{f[k]:.3f}" for k in ("censat", "alpha", "hsat", "sd", "lowc", "simple")) + "\n")
