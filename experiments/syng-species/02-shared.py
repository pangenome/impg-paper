#!/usr/bin/env python3
"""Shared syncmers and walk runs between each S288C#0 100 kb tile and its homologous regions in the other yeast11 haplotypes.
Usage: 02-shared.py SYNCMERS_TSV SYNCMER_LEN WINDOWS_TSV FASTGA_BED_DIR DIVERGENCE_HAPS_TSV OUT_PREFIX [WALK_ANCHORS]
SYNCMERS_TSV: output of syncmers (name, start, orientation, hash). FASTGA_BED_DIR/<tile>.bed: impg query rows on the FastGA PAF (homologous regions).
For tile syncmers s_0..s_n-1 (S288C order) and haplotype H (syncmers inside the FastGA rows of H on the tile's chromosome):
  shared(i): the canonical string of s_i occurs in H's homologous region.
  link(i): s_i and s_i+1 are also adjacent in H, in the same relative orientation and at the same bp offset; this is what one
           step of the GBWT walk in impg (syngBWTmatchNext with offset) needs.
  walk run: maximal chain of links; length in syncmers = links + 1.
  impg seeds: the tile is cut into blocks of WALK_ANCHORS (default 5) consecutive syncmers at 0, W, 2W, ... plus one block
           ending the run (src/syng.rs push_walk_seed_tasks_from_run); a seed hits H when all its W-1 links exist.
  theory (also expected walk runs of >= 5 syncmers): with d = alignment events (mismatch + gap events) per aligned base from 01-divergence, a syncmer is identical with
           probability (1-d)^L, a link with (1-d)^(span of both), a seed with (1-d)^(span of its W syncmers); expected counts are
           multiplied by the FastGA aligned fraction of the haplotype.
Writes OUT_PREFIX.haps.tsv, OUT_PREFIX.runlen.tsv (run length histogram per haplotype) and OUT_PREFIX.tiles.tsv."""
import sys, re, collections, datetime, bisect
def log(m): print(f"[{datetime.datetime.now().isoformat(timespec='seconds')}] {m}", file=sys.stderr, flush=True)
syn_tsv, L, wtsv, bdir, divtsv, out = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4], sys.argv[5], sys.argv[6]
W = int(sys.argv[7]) if len(sys.argv) > 7 else 5
log(f"inputs: syncmers {syn_tsv} L={L}, windows {wtsv}, FastGA rows {bdir}, divergence {divtsv}, walk anchors {W}")
chrom = lambda s: re.sub(r"_\d+$", "", s.split("#")[2])
hap = lambda s: "#".join(s.split("#")[:2])
div = {r[0]: r for r in (l.rstrip("\n").split("\t") for l in open(divtsv)) if r[0] != "haplotype"}
HAPS = list(div)
tiles = [(i, t[1], int(t[2]), int(t[3])) for i, t in enumerate(l.rstrip("\n").split("\t") for l in open(wtsv)) if t[4] == "tile"]
SYN = collections.defaultdict(list)  # sequence -> [(pos, orient, hash)] in position order
n = 0
for l in open(syn_tsv):
    name, p, o, h = l.rstrip("\n").split("\t"); SYN[name].append((int(p), 1 if o == "+" else -1, h)); n += 1
log(f"read {n} syncmers on {len(SYN)} sequences")
POS = {k: [x[0] for x in v] for k, v in SYN.items()}
HP = collections.defaultdict(collections.Counter); RL = collections.defaultdict(collections.Counter)
to = open(out + ".tiles.tsv", "w")
to.write("tile\thaplotype\tsyncmers\tshared\tlinks\tseeds\tseeds_hit\tsliding5_hit\truns_ge5\tbp_in_runs_ge5\n")
for (ti, tchr, ts, te) in tiles:
    S = [x for x in SYN[tchr] if ts <= x[0] and x[0] + L <= te]
    ns = len(S)
    rows = collections.defaultdict(list)
    for l in open(f"{bdir}/{ti}.bed"):
        t, a, b = l.split("\t")[:3]
        if hap(t) in div and chrom(t) == chrom(tchr): rows[hap(t)].append((t, int(a), int(b)))
    blocks = [list(range(s, s + W)) for s in range(0, ns - W + 1, W)]
    if ns >= W and ns % W: blocks.append(list(range(ns - W, ns)))
    for h in HAPS:
        occ = collections.defaultdict(list)  # hash -> [(seq, index)]
        for (t, a, b) in rows[h]:
            P = POS.get(t, []); lo = bisect.bisect_left(P, a); hi = bisect.bisect_left(P, b - L + 1)
            for j in range(lo, hi): occ[SYN[t][j][2]].append((t, j))
        shared = [S[i][2] in occ for i in range(ns)]
        link = [False] * max(ns - 1, 0)
        for i in range(ns - 1):
            if not (shared[i] and shared[i + 1]): continue
            gap = S[i + 1][0] - S[i][0]
            for (t, j) in occ[S[i][2]]:
                r = SYN[t][j][1] * S[i][1]; k = j + r
                if 0 <= k < len(SYN[t]):
                    y = SYN[t][k]
                    if y[2] == S[i + 1][2] and y[1] * S[i + 1][1] == r and abs(y[0] - SYN[t][j][0]) == gap: link[i] = True; break
        runs = []; cur = 1
        for i in range(ns - 1):
            if link[i]: cur += 1
            else: runs.append(cur); cur = 1
        if ns: runs.append(cur)
        # runs of length 1 that are not shared are not runs of shared syncmers: count them separately
        start = 0; bp5 = 0; nruns5 = 0
        for r in runs:
            if r == 1 and not shared[start]: RL[h][0] += 1
            else:
                RL[h][r] += 1
                if r >= 5: nruns5 += 1; bp5 += S[start + r - 1][0] + L - S[start][0]
            start += r
        hit = sum(all(shared[b[0]:b[-1] + 1]) and all(link[b[0]:b[-1]]) for b in blocks)
        slide = sum(all(shared[i:i + W]) and all(link[i:i + W - 1]) for i in range(ns - W + 1)) if ns >= W else 0
        d = float(div[h][7]) / 1000  # alignment events per aligned base
        af = float(div[h][4])
        ex_sh = af * ns * (1 - d) ** L
        ex_ln = af * sum((1 - d) ** (S[i + 1][0] + L - S[i][0]) for i in range(ns - 1))
        ex_seed = af * sum((1 - d) ** (S[b[-1]][0] + L - S[b[0]][0]) for b in blocks)
        # expected walk runs of >= 5 syncmers: run starts at i (link i-1 absent) and links i..i+3 present
        ex_r5 = af * sum((1 - (1 - d) ** (S[i][0] + L - S[i - 1][0]) if i else 1) * (1 - d) ** (S[i + 4][0] + L - S[i][0]) for i in range(ns - 4))
        c = HP[h]; c["syncmers"] += ns; c["shared"] += sum(shared); c["links"] += sum(link); c["seeds"] += len(blocks); c["seeds_hit"] += hit
        c["sliding5"] += max(ns - W + 1, 0); c["sliding5_hit"] += slide; c["runs_ge5"] += nruns5; c["bp_runs_ge5"] += bp5; c["tile_bp"] += te - ts
        c["tiles_with_seed_hit"] += hit > 0
        c["ex_shared"] += ex_sh; c["ex_links"] += ex_ln; c["ex_seeds"] += ex_seed; c["ex_runs_ge5"] += ex_r5
        to.write(f"{ti}\t{h}\t{ns}\t{sum(shared)}\t{sum(link)}\t{len(blocks)}\t{hit}\t{slide}\t{nruns5}\t{bp5}\n")
    log(f"tile {ti} {tchr}:{ts}-{te}: {ns} syncmers; seeds hit " + " ".join(f"{h}={HP[h]['seeds_hit']}" for h in HAPS))
to.close()
with open(out + ".haps.tsv", "w") as o:
    o.write("haplotype\tspecies\tL\twalk_anchors\tsyncmers\tshared\tshared_frac\texp_shared_frac\tlinks\tlink_frac\texp_link_frac\tseeds\tseeds_hit\tseed_frac\texp_seed_frac\tsliding_hit_frac\truns_ge5\tbp_in_runs_ge5\tfrac_tile_bp_in_runs_ge5\ttiles_with_seed_hit\texp_runs_ge5\n")
    for h in HAPS:
        c = HP[h]; ns = c["syncmers"]
        row = (f"{h}\t{div[h][1]}\t{L}\t{W}\t{ns}\t{c['shared']}\t{c['shared']/ns:.5f}\t{c['ex_shared']/ns:.5f}\t{c['links']}\t{c['links']/ns:.5f}\t{c['ex_links']/ns:.5f}\t"
               f"{c['seeds']}\t{c['seeds_hit']}\t{c['seeds_hit']/c['seeds']:.5f}\t{c['ex_seeds']/c['seeds']:.6f}\t{c['sliding5_hit']/c['sliding5']:.5f}\t"
               f"{c['runs_ge5']}\t{c['bp_runs_ge5']}\t{c['bp_runs_ge5']/c['tile_bp']:.5f}\t{c['tiles_with_seed_hit']}\t{c['ex_runs_ge5']:.2f}")
        o.write(row + "\n"); log(row)
with open(out + ".runlen.tsv", "w") as o:
    o.write("haplotype\trun_length\tcount\n")
    for h in HAPS:
        for r in sorted(RL[h]): o.write(f"{h}\t{r}\t{RL[h][r]}\n")
log("done")
