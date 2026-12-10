#!/usr/bin/env python3
"""Reproduce impg's syng query seed-frequency filter outside impg, per query window.

Usage: 03_filter.py NODES_DIR FAI REF_PREFIX TILE_BP OUTDIR

Windows: every REF_PREFIX sequence tiled into non-overlapping TILE_BP windows (last one shorter, kept),
plus each whole sequence. Seed nodes of a window = distinct unsigned nodes whose syncmer starts in
[start, end) on the reference path (src/syng.rs query_region_with_anchors_ext_visited_seed_filtered,
query extension 0). Drop count = floor(n * fraction); dropped = first drop count nodes ordered by
count descending, node id ascending (src/syng.rs top_frequency_seed_nodes).
Percentiles are nearest-rank: value at rank ceil(q * n) of the ascending counts.
"""
import sys, os, math, time, bisect, statistics

def log(msg):
    print(f"[{time.strftime('%F %T %Z')}] {msg}", file=sys.stderr, flush=True)

nodes_dir, fai, ref_prefix, tile, outdir = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5]
FRACTIONS = [0.0005, 0.005, 0.05]
log(f"inputs nodes_dir={nodes_dir} fai={fai} ref_prefix={ref_prefix} tile={tile} fractions={FRACTIONS}")

def nearest_rank(sorted_vals, q):
    return sorted_vals[max(1, math.ceil(q * len(sorted_vals))) - 1]

count, nhap = {}, {}
with open(f"{nodes_dir}/node_counts.tsv") as f:
    next(f)
    for line in f:
        n, c, _, _, h = line.split("\t")
        count[int(n)] = int(c)
        nhap[int(n)] = int(h)
all_counts = sorted(count.values())
log(f"nodes={len(count)} count median={statistics.median(all_counts)} p99={nearest_rank(all_counts, 0.99)} max={all_counts[-1]}")

syn = {}
with open(f"{nodes_dir}/ref_syncmers.tsv") as f:
    next(f)
    for line in f:
        c, p, s = line.split("\t")
        syn.setdefault(c, []).append((int(p), int(s)))

lengths = {}
with open(fai) as f:
    for line in f:
        name, ln = line.split("\t")[:2]
        if name.startswith(ref_prefix):
            lengths[name] = int(ln)
if set(lengths) != set(syn):
    raise SystemExit("FASTA index and syncmer table disagree on reference sequences")

windows = []
for c in sorted(lengths):
    for s in range(0, lengths[c], tile):
        windows.append((f"{c}:{s}-{min(s + tile, lengths[c])}", c, s, min(s + tile, lengths[c]), "tile"))
    windows.append((f"{c}:0-{lengths[c]}", c, 0, lengths[c], "whole"))
log(f"windows={len(windows)} (tiles {sum(1 for w in windows if w[4] == 'tile')}, whole {sum(1 for w in windows if w[4] == 'whole')})")

os.makedirs(outdir, exist_ok=True)
with open(f"{outdir}/windows.tsv", "w") as o:
    for w in windows:
        o.write("\t".join(map(str, w)) + "\n")

wo = open(f"{outdir}/window_filter.tsv", "w")
wo.write("window\tchrom\tstart\tend\tkind\tsyncmer_steps\tn_distinct\tmax_count\tmedian_count\tp99_count\t"
         + "\t".join(f"drop_{fr}" for fr in FRACTIONS) + "\n")
do = open(f"{outdir}/dropped_nodes.tsv", "w")
do.write("window\tkind\tfraction\trank\tnode\tcount\tn_haplotypes\tcount_over_median\tcount_over_p99\twindow_median\twindow_p99\tpositions_in_window\tn_positions_in_window\n")
for wid, c, s, e, kind in windows:
    steps = syn[c][bisect.bisect_left(syn[c], (s, -10**9)):bisect.bisect_left(syn[c], (e, -10**9))]
    pos_by_node = {}
    for p, sn in steps:
        pos_by_node.setdefault(abs(sn), []).append(f"{p}{'+' if sn > 0 else '-'}")
    occ = [(n, count[n]) for n in pos_by_node]
    vals = sorted(v for _, v in occ)
    n = len(occ)
    med, p99 = statistics.median(vals), nearest_rank(vals, 0.99)
    ranked = sorted(occ, key=lambda x: (-x[1], x[0]))
    drops = []
    for fr in FRACTIONS:
        k = math.floor(n * fr)
        drops.append(k)
        for r, (node, cnt) in enumerate(ranked[:k], 1):
            do.write(f"{wid}\t{kind}\t{fr}\t{r}\t{node}\t{cnt}\t{nhap[node]}\t{cnt / med:.2f}\t{cnt / p99:.2f}\t{med}\t{p99}\t"
                     f"{','.join(pos_by_node[node])}\t{len(pos_by_node[node])}\n")
    wo.write(f"{wid}\t{c}\t{s}\t{e}\t{kind}\t{len(steps)}\t{n}\t{vals[-1]}\t{med}\t{p99}\t" + "\t".join(map(str, drops)) + "\n")
    log(f"{wid}: steps={len(steps)} distinct={n} max={vals[-1]} median={med} p99={p99} drops={drops}")
wo.close()
do.close()
log("done")
