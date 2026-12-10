#!/usr/bin/env python3
"""Part B tables and the Part A verification against impg EMITPROF.

Usage: 05_compare.py W
Reads W/a/windows.tsv, W/a/window_filter.tsv, W/b/runs/{plain,x}/{frac}/{idx}.rep{1,2,3}.{bed,err}.
Writes into W/b/:
  verify.tsv           per window and fraction: our n_distinct, 2 x max path occurrences, drop count vs the
                       first EMITPROF line of the plain run (the queried window itself)
  runs.tsv             per window, mode, fraction: rows, bp, EMITPROF sums, median wall and peak RSS of 3 repeats
  summary.tsv          per window kind (tile/whole), mode, fraction: totals and gained/lost rows vs fraction 0
  bp_per_genome.tsv    per window kind, mode, fraction, target SAMPLE#HAP: rows and bp
  lost_gained.tsv      every gained or lost row vs fraction 0 with its size
  determinism.tsv      BED identical across the 3 repeats?
A row of run F is gained if no row of run 0 for the same window overlaps it on the same target sequence;
a row of run 0 is lost if no row of run F overlaps it. bp = sum of row lengths (end - start).
"""
import sys, re, statistics, hashlib, collections, time

def log(msg):
    print(f"[{time.strftime('%F %T %Z')}] {msg}", file=sys.stderr, flush=True)

W = sys.argv[1]
FR = ["0", "0.0005", "0.005", "0.05"]
MODES = ["plain", "x"]
win = [l.rstrip("\n").split("\t") for l in open(f"{W}/a/windows.tsv")]
filt = {}
with open(f"{W}/a/window_filter.tsv") as f:
    h = next(f).rstrip("\n").split("\t")
    for l in f:
        r = dict(zip(h, l.rstrip("\n").split("\t")))
        filt[r["window"]] = r
log(f"windows {len(win)}")

def wall(s):
    p = s.split(":")
    return sum(float(x) * 60 ** i for i, x in enumerate(reversed(p)))

def parse(mode, fr, idx, rep):
    base = f"{W}/b/runs/{mode}/{fr}/{idx}.rep{rep}"
    err = open(base + ".err").read()
    ep = [dict(kv.split("=") for kv in re.findall(r"\b\w+=\S+", l)) for l in err.splitlines() if l.startswith("EMITPROF") and "seed_nodes=" in l]
    if not ep:
        raise SystemExit(f"no EMITPROF in {base}.err")
    w = wall(re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)", err).group(1))
    rss = int(re.search(r"Maximum resident set size \(kbytes\): (\d+)", err).group(1))
    if "Exit status: 0" not in err:
        raise SystemExit(f"non-zero exit in {base}.err")
    bedtxt = open(base + ".bed").read()
    rows = [l.split("\t") for l in bedtxt.splitlines() if l]
    return ep, w, rss, rows, hashlib.md5(bedtxt.encode()).hexdigest()

R = {}
for idx, (wid, c, s, e, kind) in enumerate(win):
    for m in MODES:
        for fr in FR:
            reps = [parse(m, fr, idx, r) for r in (1, 2, 3)]
            R[(idx, m, fr)] = reps
log("parsed all runs")

with open(f"{W}/b/determinism.tsv", "w") as o:
    o.write("window\tmode\tfraction\tbed_md5_identical_3reps\temitprof_seeds_identical_3reps\n")
    nd = 0
    for (idx, m, fr), reps in sorted(R.items()):
        same = len({x[4] for x in reps}) == 1
        same_ep = len({tuple(d.get("seeds") for d in x[0]) for x in reps}) == 1
        nd += (not same) + (not same_ep)
        o.write(f"{win[idx][0]}\t{m}\t{fr}\t{same}\t{same_ep}\n")
log(f"determinism: {nd} non-identical cases")

# verification of Part A on the queried window itself (first EMITPROF line); plain and -x runs
nmatch = nmis = 0
with open(f"{W}/b/verify.tsv", "w") as o:
    o.write("window\tmode\tfraction\tours_n_distinct\timpg_seed_nodes\tours_2x_max\timpg_max_seed_occurrences\tours_drop\timpg_top_drop\tmatch\n")
    for idx, (wid, c, s, e, kind) in enumerate(win):
        f = filt[wid]
        for m in MODES:
            for fr in FR:
                ep = R[(idx, m, fr)][0][0][0]
                ours_drop = 0 if fr == "0" else int(f[f"drop_{fr}"])
                ok = (int(f["n_distinct"]) == int(ep["seed_nodes"]) and 2 * int(f["max_count"]) == int(ep["max_seed_occurrences"])
                      and ours_drop == int(ep["top_drop"]))
                nmatch += ok
                nmis += not ok
                o.write(f"{wid}\t{m}\t{fr}\t{f['n_distinct']}\t{ep['seed_nodes']}\t{2 * int(f['max_count'])}\t{ep['max_seed_occurrences']}\t{ours_drop}\t{ep['top_drop']}\t{ok}\n")
log(f"verify: match {nmatch}, mismatch {nmis}")

def overlaps(a, rows):
    return any(b[0] == a[0] and int(b[1]) < int(a[2]) and int(a[1]) < int(b[2]) for b in rows)

with open(f"{W}/b/runs.tsv", "w") as o, open(f"{W}/b/lost_gained.tsv", "w") as lg:
    o.write("window\tkind\tmode\tfraction\trows\tbp\temitprof_lines\tseed_nodes_first\ttop_drop_first\tseeds_sum\tlocated_hits_sum\tskipped_frequency_sum\twall_s_median\twall_s_reps\tpeak_rss_kb_median\n")
    lg.write("window\tkind\tmode\tfraction\tstatus\ttarget\tstart\tend\tsize_bp\tstrand\n")
    S = collections.defaultdict(lambda: collections.Counter())
    G = collections.defaultdict(lambda: collections.Counter())
    WALL = collections.defaultdict(list)
    RSS = collections.defaultdict(list)
    for idx, (wid, c, s, e, kind) in enumerate(win):
        for m in MODES:
            base_rows = R[(idx, m, "0")][0][3]
            for fr in FR:
                reps = R[(idx, m, fr)]
                ep, _, _, rows, _ = reps[0]
                bp = sum(int(r[2]) - int(r[1]) for r in rows)
                wm = statistics.median(x[1] for x in reps)
                rm = statistics.median(x[2] for x in reps)
                seeds = sum(int(d["seeds"]) for d in ep if "seeds" in d)
                hits = sum(int(d["located_hits"]) for d in ep)
                skf = sum(int(d["skipped_frequency"]) for d in ep)
                o.write(f"{wid}\t{kind}\t{m}\t{fr}\t{len(rows)}\t{bp}\t{len(ep)}\t{ep[0]['seed_nodes']}\t{ep[0]['top_drop']}\t{seeds}\t{hits}\t{skf}\t{wm:.2f}\t{','.join(f'{x[1]:.2f}' for x in reps)}\t{rm:.0f}\n")
                k = (kind, m, fr)
                gained = [r for r in rows if not overlaps(r, base_rows)]
                lost = [r for r in base_rows if not overlaps(r, rows)]
                for st, lst in (("gained", gained), ("lost", lost)):
                    for r in lst:
                        lg.write(f"{wid}\t{kind}\t{m}\t{fr}\t{st}\t{r[0]}\t{r[1]}\t{r[2]}\t{int(r[2]) - int(r[1])}\t{r[5] if len(r) > 5 else '.'}\n")
                S[k].update(rows=len(rows), bp=bp, seeds=seeds, hits=hits, skipped_frequency=skf, emitprof_lines=len(ep),
                            gained=len(gained), gained_bp=sum(int(r[2]) - int(r[1]) for r in gained),
                            lost=len(lost), lost_bp=sum(int(r[2]) - int(r[1]) for r in lost),
                            windows_with_change=int(bool(gained or lost)))
                WALL[k].append(wm)
                RSS[k].append(rm)
                for r in rows:
                    hap = "#".join(r[0].split("#")[:2])
                    G[k + (hap,)].update(rows=1, bp=int(r[2]) - int(r[1]))

with open(f"{W}/b/summary.tsv", "w") as o:
    cols = ["rows", "bp", "gained", "gained_bp", "lost", "lost_bp", "windows_with_change", "seeds", "hits", "skipped_frequency", "emitprof_lines"]
    o.write("kind\tmode\tfraction\twindows\t" + "\t".join(cols) + "\twall_s_sum_of_medians\twall_s_max\tpeak_rss_kb_median\tpeak_rss_kb_max\n")
    for kind in ("tile", "whole"):
        for m in MODES:
            for fr in FR:
                k = (kind, m, fr)
                o.write(f"{kind}\t{m}\t{fr}\t{len(WALL[k])}\t" + "\t".join(str(S[k][c]) for c in cols)
                        + f"\t{sum(WALL[k]):.2f}\t{max(WALL[k]):.2f}\t{statistics.median(RSS[k]):.0f}\t{max(RSS[k]):.0f}\n")
with open(f"{W}/b/bp_per_genome.tsv", "w") as o:
    o.write("kind\tmode\tfraction\ttarget_haplotype\trows\tbp\n")
    for k in sorted(G):
        o.write("\t".join(k) + f"\t{G[k]['rows']}\t{G[k]['bp']}\n")
log("done")
