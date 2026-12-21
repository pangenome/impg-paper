#!/usr/bin/env python3
"""yeast11 SYNG settings vs the FastGA projection (window-offtarget c4a2e65), per window kind (tile = 129 x 100 kb, w2000, w5000).
Usage: python3 -I 02-compare-yeast11.py Y11W W OUT_TSV BASE LABEL...   (Y11W: windows.tsv, fastga/<i>.bed; W/y11/LABEL/<i>.{bed,err})
Per window: union of intervals per target contig, strand ignored, the query interval subtracted, summed (as compare-scaffold-mass.py).
true bp = shared with FastGA; removed bp = BASE bp not covered by LABEL, split into true (shared with FastGA) and false.
Wall and RSS: sum of per-query wall clock and max of per-query max RSS (/usr/bin/time -v), 32 queries at a time on a shared lambda01."""
import sys, re, collections, time
Y11W, W, OUT, BASE, *LABS = sys.argv[1:]
log = lambda m: print(f"[{time.strftime('%F %T %Z')}] {m}", file=sys.stderr, flush=True)
log(f"start: windows {Y11W}, runs {W}/y11, base {BASE}, labels {LABS}")
win = [l.rstrip("\n").split("\t") for l in open(f"{Y11W}/windows.tsv")]
KINDS = ["tile", "w2000", "w5000"]
chrom = lambda c: re.sub(r"_\d+$", "", c.split("#")[2])
def union(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]: out[-1][1] = max(out[-1][1], e)
        else: out.append([s, e])
    return out
def minus(iv, s0, e0):
    r = []
    for s, e in iv:
        if e <= s0 or s >= e0: r.append([s, e]); continue
        if s < s0: r.append([s, s0])
        if e > e0: r.append([e0, e])
    return r
L = lambda iv: sum(e - s for s, e in iv)
def inter(a, b):
    i = j = x = 0
    while i < len(a) and j < len(b):
        x += max(0, min(a[i][1], b[j][1]) - max(a[i][0], b[j][0]))
        if a[i][1] < b[j][1]: i += 1
        else: j += 1
    return x
def isect(a, b):
    i = j = 0; r = []
    while i < len(a) and j < len(b):
        s, e = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if s < e: r.append([s, e])
        if a[i][1] < b[j][1]: i += 1
        else: j += 1
    return r
def load(d, i, w):
    rows = [l.split("\t")[:3] for l in open(f"{d}/{i}.bed") if l.strip()]
    per = collections.defaultdict(list)
    for t, s, e in rows: per[t].append((int(s), int(e)))
    return len(rows), {t: minus(union(v), int(w[2]), int(w[3])) if t == w[1] else union(v) for t, v in per.items()}
def stat(d, i):
    t = [l for l in open(f"{d}/{i}.err") if "Elapsed (wall clock)" in l or "Maximum resident" in l]
    wall = sum(float(x) * 60 ** k for k, x in enumerate(reversed(t[0].split(": ")[1].strip().split(":"))))
    return wall, int(t[1].split(": ")[1])
cols = ["kind", "label", "windows", "windows_nonself", "rows", "bp", "same_bp", "same_true_bp", "fastga_same_bp", "same_precision", "same_recall",
        "other_bp", "other_true_bp", "fastga_other_bp", "removed_true_bp", "removed_false_bp", "removed_false_other_bp", "added_bp", "wall_sum_s", "max_rss_kb"]
o = open(OUT, "w"); o.write("\t".join(cols) + "\n")
for kind in KINDS:
    idx = [i for i, w in enumerate(win) if w[4] == kind]
    fg = {i: load(f"{Y11W}/fastga", i, win[i])[1] for i in idx}
    base = {i: load(f"{W}/y11/{BASE}", i, win[i])[1] for i in idx}
    for lab in [BASE] + LABS:
        a = collections.Counter(); a["windows"] = len(idx); rss = 0
        for i in idx:
            n, m = load(f"{W}/y11/{lab}", i, win[i]); a["rows"] += n
            wl, r = stat(f"{W}/y11/{lab}", i); a["wall_sum_s"] += wl; rss = max(rss, r)
            a["windows_nonself"] += any(L(v) for v in m.values())
            for c in set(m) | set(fg[i]) | set(base[i]):
                x, f, b = m.get(c, []), fg[i].get(c, []), base[i].get(c, [])
                k = "same" if chrom(c) == chrom(win[i][1]) else "other"
                a["bp"] += L(x); a[f"{k}_bp"] += L(x); a[f"{k}_true_bp"] += inter(x, f); a[f"fastga_{k}_bp"] += L(f)
                # base bp not covered by this label
                kept = isect(b, x); lost_t = inter(b, f) - inter(kept, f); lost = L(b) - L(kept)
                a["removed_true_bp"] += lost_t; a["removed_false_bp"] += lost - lost_t
                if k == "other": a["removed_false_other_bp"] += lost - lost_t
                a["added_bp"] += L(x) - L(kept)
        a["same_precision"] = f"{a['same_true_bp'] / a['same_bp']:.3f}" if a["same_bp"] else "nan"
        a["same_recall"] = f"{a['same_true_bp'] / a['fastga_same_bp']:.3f}"
        a["wall_sum_s"] = f"{a['wall_sum_s']:.1f}"; a["max_rss_kb"] = rss
        a["kind"], a["label"] = kind, lab
        o.write("\t".join(str(a[c]) for c in cols) + "\n")
        log(f"{kind} {lab}: other_bp {a['other_bp']}, same recall {a['same_recall']}, windows_nonself {a['windows_nonself']}")
log("end")
