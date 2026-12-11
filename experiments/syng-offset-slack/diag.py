#!/usr/bin/env python3
"""Diagnostic: why do walk seeds of the 129 S288C#0 tiles miss a haplotype? Reads SLACKDIAG lines of the diag build (one per seed and slack:
strand, min and max query position, span, largest step offset, slack, contigs hit), deduplicated per tile by (strand, qmin, qmax, slack).
For every seed and haplotype other than S288C#0: 'exact' = hit at slack 0; 'offset_only_le_s' = missed at slack 0, hit at slack <= s (same nodes,
spacing off by <= s bp per step); 'node' = missed even at slack 8. Two scopes: a hit on the tile's chromosome of that haplotype (same_chr), or anywhere in it (any).
Usage: diag.py WINDOWS_TSV DIAG_DIR GROUPS_TSV OUT_DIR   (GROUPS_TSV: haplotype <TAB> group, without the query haplotype; tile class = windows column 6, else all)  -> OUT_DIR/diag_split.tsv, diag_seeds.tsv, diag_largest_step_offset.tsv (histogram of the largest step offset per seed)"""
import sys, re, os, collections, datetime
def log(m): print(f"[{datetime.datetime.now().isoformat(timespec='seconds')}] {m}", file=sys.stderr, flush=True)
wtsv, ddir, gtsv, out = sys.argv[1:5]; os.makedirs(out, exist_ok=True)
SP = dict(l.rstrip("\n").split("\t")[:2] for l in open(gtsv)); GR = list(dict.fromkeys(SP.values()))
SL = [0, 1, 2, 4, 8]; L = 63
chrom = lambda s: re.sub(r"_\d+$", "", s.split("#")[2]); hap = lambda s: "#".join(s.split("#")[:2])
cls = lambda first: "exact" if first == 0 else ("node" if first == 99 else f"offset_{first}")
tiles = [(i, t[1], t[5] if len(t) > 5 else "all") for i, t in enumerate(l.rstrip("\n").split("\t") for l in open(wtsv)) if t[4] == "tile"]
CL = ["all"] + sorted({t[2] for t in tiles} - {"all"})
cnt = collections.Counter(); seeds = collections.Counter(); hist = collections.Counter()
for ti, tchr, tcl in tiles:
    S = collections.defaultdict(dict); calls = []; maxoff = {}
    for l in open(f"{ddir}/{ti}.err"):
        if l.startswith("SLACKDIAG_CALL"): calls.append(int(l.split("\t")[1])); continue
        if not l.startswith("SLACKDIAG\t"): continue
        _, st, qa, qb, span, mo, sl, ctg = l.rstrip("\n").split("\t")
        key = (st, int(qa), int(qb)); S[key][int(sl)] = ctg.split(",") if ctg else []; maxoff[key] = int(mo)
    if len(calls) != 1: log(f"tile {ti}: {len(calls)} walk-seed calls with {calls} seeds; seeds deduplicated by (strand, qmin, qmax)")
    if not S: sys.exit(f"tile {ti}: no SLACKDIAG lines in {ddir}/{ti}.err")
    for key, d in S.items():
        if sorted(d) != SL: sys.exit(f"tile {ti} seed {key}: slacks {sorted(d)}")
        seeds["seeds"] += 1; seeds["seeds_gap_gt_L"] += maxoff[key] > L; hist[maxoff[key]] += 1
        for scope in ("same_chr", "any"):
            ok = lambda c, h: hap(c) == h and (scope == "any" or chrom(c) == chrom(tchr))
            best = collections.defaultdict(lambda: 99)
            for h, g in SP.items():
                first = next((s for s in SL if any(ok(c, h) for c in d[s])), 99)
                for cl in {"all", tcl}: cnt[cl, scope, "pair", g, cls(first)] += 1
                best[g] = min(best[g], first)  # per seed and group: the best haplotype of the group
            for g, first in best.items():
                for cl in {"all", tcl}: cnt[cl, scope, "seed", g, cls(first)] += 1
log(f"seeds {seeds['seeds']} (both strands), with a step offset > L={L} bp (a syncmer-free gap): {seeds['seeds_gap_gt_L']}")
with open(f"{out}/diag_split.tsv", "w") as o:
    o.write("class\tscope\tunit\tgroup\ttotal\texact\tmissed_at_0\toffset_only_le1\toffset_only_le2\toffset_only_le4\toffset_only_le8\tnode\tfrac_missed_recoverable_by_offset_le8\n")
    for cl, scope, unit, g in ((cl, sc, u, g) for cl in CL for sc in ("same_chr", "any") for u in ("pair", "seed") for g in GR):
                c = lambda k: cnt[cl, scope, unit, g, k]
                tot = sum(c(k) for k in ["exact", "node"] + [f"offset_{s}" for s in SL[1:]]); miss = tot - c("exact")
                cum = [sum(c(f"offset_{t}") for t in SL[1:] if t <= s) for s in SL[1:]]
                row = [cl, scope, unit, g, tot, c("exact"), miss] + cum + [c("node"), f"{cum[-1]/miss:.5f}" if miss else "nan"]
                o.write("\t".join(map(str, row)) + "\n"); log("\t".join(map(str, row)))
with open(f"{out}/diag_seeds.tsv", "w") as o:
    o.write(f"seeds\t{seeds['seeds']}\nseeds_with_step_offset_gt_{L}\t{seeds['seeds_gap_gt_L']}\n")
with open(f"{out}/diag_largest_step_offset.tsv", "w") as o:
    o.write("largest_step_offset_bp\tseeds\n" + "".join(f"{k}\t{v}\n" for k, v in sorted(hist.items())))
log("done")
