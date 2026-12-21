"""Summarize 08-mal1core.sh: refine per build and input, the chain-gap sweep, and per-haplotype query pieces.

Usage: python3 -I 08-summary.py OUT_DIR   (writes OUT_DIR/summary.refine.tsv, summary.haplotypes.tsv, summary.pieces.tsv)
"""
import sys, time, statistics
from collections import defaultdict

o = sys.argv[1]
log = lambda m: print(f"[{time.strftime('%Y-%m-%dT%H:%M:%S%z')}] {m}", file=sys.stderr, flush=True)
log(f"start summary of {o}")
runs = defaultdict(list)
for line in open(f"{o}/runs.tsv"):
    c = line.rstrip("\n").split("\t")
    if c[0] == "run" or c[1] == "debug":
        continue
    assert c[2] == "0", f"run {c[0]} rep {c[1]} exit {c[2]}"
    runs[c[0]].append((float(c[3]), float(c[4]), int(c[5])))


def refine(name):
    row = [l.rstrip("\n").split("\t") for l in open(f"{o}/{name}.rep1.tsv") if not l.startswith("#")]
    assert len(row) == 1, f"{name}: {len(row)} rows"
    c, s, e, _, before, after, left, right = row[0]
    sup = {}
    for l in open(f"{o}/{name}.rep1.support.bed"):
        seq, a, b, _ = l.rstrip("\n").split("\t")
        sup.setdefault("#".join(seq.split("#")[:2]), []).append((seq, int(a), int(b)))
    return int(s), int(e), int(before), int(after), int(left), int(right), sup


with open(f"{o}/summary.refine.tsv", "w") as fh:
    fh.write("run\treps\tmedian_wall_s\tmedian_user_s\tmax_rss_kib\twindow\twindow_bp\tleft_ext\tright_ext\tsupport_before\tsupport_after\tspanning (haplotype homolog bp)\n")
    for name, t in runs.items():
        s, e, before, after, left, right, sup = refine(name)
        span = ",".join(f"{h} {q}:{a}-{b} {b - a}" for h in sorted(sup) for q, a, b in sup[h]) or "-"
        fh.write(f"{name}\t{len(t)}\t{statistics.median(x[0] for x in t):.2f}\t{statistics.median(x[1] for x in t):.2f}\t"
                 f"{max(x[2] for x in t)}\tchrVII:{s}-{e}\t{e - s}\t{left}\t{right}\t{before}\t{after}\t{span}\n")
        log(f"{name}: {len(t)} reps, window {s}-{e}, support {before} -> {after}, spanning {sorted(sup)}")

# Per haplotype, new build: homolog range spanning the refined window on SYNG vs PAF (paf.cer), and the bp difference
sy, pc = refine("new.syng"), refine("new.paf.cer")
haps = sorted({l.split("\t")[0].split("#")[0] + "#" + l.split("\t")[0].split("#")[1] for l in open(f"{o}/q.syng.syng.win.d10k.bed")} - {"S288C#0"})
with open(f"{o}/summary.haplotypes.tsv", "w") as fh:
    fh.write("haplotype\tsyng_window\tsyng_spans\tsyng_homolog\tsyng_bp\tpaf_window\tpaf_spans\tpaf_homolog\tpaf_bp\tsyng_minus_paf_bp\n")
    for h in haps:
        row, bp = [h], []
        for r in (sy, pc):
            got = r[6].get(h, [])
            n = sum(b - a for _, a, b in got)
            bp.append(n)
            row += [f"chrVII:{r[0]}-{r[1]}", "yes" if got else "no", ",".join(f"{q}:{a}-{b}" for q, a, b in got) or "-", str(n)]
        row.append(str(bp[0] - bp[1]) if bp[0] and bp[1] else "NA")
        fh.write("\t".join(row) + "\n")
        log(f"haplotype {h}: syng {row[2]} {row[4]} bp, paf {row[6]} {row[8]} bp")

# Per haplotype query pieces (impg query -o bed) on each refined window, both inputs, -d 10k and --no-merge
with open(f"{o}/summary.pieces.tsv", "w") as fh:
    fh.write("input\twindow_of\tmerge\thaplotype\tpieces\ttotal_bp\tranges\n")
    for inp in ("syng", "paf.cer"):
        for w in ("syng", "paf.cer"):
            for m in ("d10k", "nomerge"):
                per = defaultdict(list)
                for l in open(f"{o}/q.{inp}.{w}.win.{m}.bed"):
                    seq, a, b = l.split("\t")[:3]
                    per["#".join(seq.split("#")[:2])].append((seq, int(a), int(b)))
                for h in sorted(per):
                    p = sorted(per[h])
                    fh.write(f"{inp}\t{w}\t{m}\t{h}\t{len(p)}\t{sum(b - a for _, a, b in p)}\t{','.join(f'{q}:{a}-{b}' for q, a, b in p)}\n")
                log(f"pieces {inp} on {w} window, {m}: {sum(len(v) for v in per.values())} rows, {len(per)} haplotypes")
log("end summary")
